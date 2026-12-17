#pragma once

#include <cuda_runtime.h>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/lj/prep/lj_site_geometry.cuh"
#include "physics/lj/forces/lj_force_math.cuh"
#include "physics/lj/pairlist/pairlist_walk.cuh"
#include "physics/bond/bond_book_math.cuh"
#include "physics/bond/bond_liq_anchor.cuh"
#include "data_set/structures/bond_catalog.h"
#include "data_set/structures/bond_workspace.h"
#include "core/configs/energy_config.h"
#include "core/configs/bond_wca_config.h"
#include "core/log/loop_bound_check.cuh"


namespace particle_craft::physics_engine::bond::lists {

	// ========================================================================
	// The liq bake, schema Б′ (plan §2.6): the LATCH. FOUR launches, one
	// phase, riding the Stage AFTER the resolve block (order (б), owner
	// 2026-07-27) — so the S_i bond leg walks THIS update's packs (the exact
	// mirror of the applied-force composition: a sleeping record exerts no
	// force and books nothing, BY CONSTRUCTION) and the latch sees e_int
	// after X1/X2 AND after this update's birth credits (the time
	// convention: events book the composition change at the OLD liq; the
	// bake books the liq change on the NEW composition — an exact path
	// decomposition, no member counted twice).
	//
	//   1. FRONT MARK (per own molecule): target = f(e_int) through the
	//      bounds table. TWO regimes by the boundary-stop rule (Ф5, owner
	//      2026-07-27 — the branch is chosen by where the molecule STANDS,
	//      and no step crosses P_BAND_BASE):
	//        THE BAND (p > base): the weight is pinned at 1 — the coordinate
	//        moves FREE (no booking, no front, no S-walk) but CAPPED
	//        (BOND_BAND_CAP/update buys the ≥ 60-update transit); a downward
	//        step stops AT the base — «порог двери».
	//        THE RAMP (p ≤ base): the stored liq is the BOOKING ANCHOR —
	//        within ±BOND_PHASE_DEADBAND it FREEZES (the «тихий стационар»;
	//        an unconditional store would leak, measured +27k units —
	//        worklog P3). Past it the molecule is a FRONT: zero s_q[mol]
	//        and let passes 2–3 book the step; the target clamps at the
	//        base — the latch books exactly up to weight 1, never past it.
	//      e == 0 ⇔ the birth ledger (the lazy rule): store f(0), never
	//      book — a birth is not a transition. The stall floor (pass 3)
	//      keeps a LIVE molecule's e ≥ 1 quantum, so a stalled debtor can
	//      never masquerade as a newborn and teleport its liq for free
	//      (владелец 2026-07-27, В2; the full birth-rule rework is a
	//      recorded deferred task — worklog).
	//   2. S ACCUM (per own dom site, area owner, fronts only): the price
	//      S_i = ∂U/∂liq_i of the blend, three legs into s_q[home mol]
	//      (int64 fixed-point atomicAdd — associative, D2):
	//        +½·λ·U_LJ_shifted(r)      over the base pairlist (ALL pairs —
	//                                   the Д2 LJ leg is blind to bonds)
	//        −½·λ·U_WCA(ε_wall, r)     over the wall list, r < r_e,
	//                                   UNBONDED only (own-row tag scan)
	//        −½·U_bond(r)              over THIS update's bond packs (no λ —
	//                                   the maturity invariant). S_i does not
	//                                   depend on liq itself: the blend U is
	//                                   LINEAR in liq — which is exactly why
	//                                   the latch equation is solvable in
	//                                   closed form.
	//   3. HOME BAKE = THE LATCH (per own molecule, fronts only): solve the
	//      self-consistency liq_new = f(e − S_i·(liq_new − liq_prev)):
	//        liq_new = clamp((f + St·liq_prev) / max(1 + St, DENOM_MIN), 0, 1)
	//      then book INTEGER-FIRST: de_q = round(−S_i·Δliq) in e-quanta,
	//      e += de_q, and STORE liq := f(e_after) — the stored (liq, e) pair
	//      is consistent on the integer grid BY CONSTRUCTION (the D2 gate's
	//      zero tolerance stands on this line). An unpayable debit STALLS
	//      (the Д10 clamp is DEAD): pay down to the 1-quantum floor, move
	//      liq by exactly the paid fraction, log BOND_PHASE_STALL with the
	//      unpaid remainder — the step is DEFERRED, never injected
	//      (u_fade_shortfall must stay identically 0; nothing feeds it).
	//   4. DISTRIBUTE (per H1 window site): the plane value = the peer-read
	//      persistent liq. The ONLY plane fill of the update: everything
	//      pre-bake (formation gates, birth δ) peer-reads the home catalogs
	//      directly, everything post-bake (WCA filter, forces, meter) reads
	//      this plane — always the APPLIED weight of this update.
	//
	// Dump paths run ONLY the distributor (BondLiqDistributePhase): the home
	// bake WRITES liq and BOOKS e_int, and a dump must never mutate.
	// ========================================================================

	// liq_from_e moved to physics/bond/bond_liq_anchor.cuh (the primitive
	// rule: the reaction product's birth anchor computes the SAME f(e)).

	struct LiqFrontMarkOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal,
			DomOps::Cfg::MOLECULES_LIMIT>;

		static constexpr int BLOCK_SIZE = 256;
		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();
			data_set::Domain* domain = data.get_domain(domain_idx);
			if (domain == nullptr) return;
			data_set::BondCatalog* catalog = data.domain_accessor.bond_catalog(domain_idx);
			data_set::BondWorkspace* bond_ws = data.workspaces.bond(domain_idx);
			const data_set::CatalogTables& cat = data.lookup_tables.catalog;

			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;
			const int count = min(static_cast<int>(domain->molecules_count),
				DomOps::Cfg::MOLECULES_LIMIT);

			for (int i = thread_idx; i < count; i += block_size) {
				const uint16_t mol_type = domain->molecules.molecule_type_id[i].index();
				const data_set::e_int_t e_raw = domain->molecules.e_int[i];
				const data_set::liq_t liq_tgt = liq_from_e(cat.liq_bounds_of(mol_type), e_raw);

				uint8_t front = 0;
				if (e_raw == 0) {
					// The LAZY BIRTH INIT, drain-guarded (В2, Ф4): the birth
					// ledger is «e == 0 AND liq == 0» — a fresh slot (the row
					// scatter zeroes it) gets f(0) stored, never booked (a
					// birth is not a transition; the bondable:false saturating
					// lift rides this store). A molecule with liq > 0 at e == 0
					// is a DRAINED DEBTOR instead: the latch's stall floor
					// keeps e ≥ 1, but OTHER doors (the clamped X2 subtraction)
					// can take e to exactly 0 — storing f(0) for it would
					// teleport the rest of its transit for free (measured:
					// +3.4k units on the Ф4 closed-NVE gate). Its step stays
					// DEFERRED — untouched, unbookable, waiting for energy.
					if (catalog->liq[i] == 0 && liq_tgt != 0) {
						catalog->liq[i] = liq_tgt;
					}
				} else {
					constexpr int BASE = core::config::bondwca::P_BAND_BASE;
					const int prev = static_cast<int>(catalog->liq[i]);
					const int tgt_raw = static_cast<int>(liq_tgt);
					if (prev > BASE || (prev == BASE && tgt_raw >= BASE)) {
						// THE RUNWAY BAND (Ф5, the boundary-stop rule — owner
						// 2026-07-27): the weight is pinned at 1 here, so the
						// stored coordinate moves FREE (nothing physical
						// changes, no booking, no S-walk) but CAPPED — the
						// cap buys the ≥ BAND_MIN_UPDATES transit the §3.1
						// descent sign needs. A downward step STOPS AT THE
						// BASE («порог двери»): the first paid kopeck of the
						// fade belongs to the ramp latch, next update. The
						// molecule parked exactly ON the base with an upward
						// target also rides this branch (free re-entry).
						constexpr int CAP = core::config::bondwca::BOND_BAND_CAP;
						int delta = tgt_raw - prev;
						delta = min(CAP, max(-CAP, delta));
						int p_new = prev + delta;
						if (p_new < BASE) p_new = BASE;   // stop at the door
						if (p_new != prev) {
							catalog->liq[i] = static_cast<data_set::liq_t>(p_new);
						}
					} else {
						// THE RAMP: the stored liq is the BOOKING ANCHOR —
						// within the deadband it FREEZES; past it pass 3
						// books the FULL step from the anchor and re-anchors
						// at f(e_after). The target clamps at the base (the
						// door from below): the latch books exactly up to
						// weight 1, never past it — the band branch takes
						// over from the base, free.
						const int tgt = min(tgt_raw, BASE);
						const int delta = tgt - prev;
						constexpr int DB = core::config::bondwca::BOND_PHASE_DEADBAND;
						if (delta > DB || delta < -DB) {
							front = 1;
							bond_ws->s_q[i] = 0;
						}
					}
				}
				bond_ws->front[i] = front;
			}
		}
	};

	struct LiqSAccumOperation {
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
			data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
			data_set::LJWorkspace& lj_data = domain_workspace->lj_data;
			data_set::BondWorkspace* bond_ws = data.workspaces.bond(domain_idx);
			const igw::DomainNeighbors& domain_neighbors = data.domains_neighbors[domain_idx];
			// The window's lj_type bytes are PALETTE indices: potentials and
			// bond scalars come from the workspace palette (global memory; this
			// pass is per site, not per pair).
			const data_set::TypePalette* pal = &lj_data.palette;

			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;

			int total_win_lj = lj_data.win_spatial.layout.total_elements;
			if (total_win_lj > WinH1Ops::Cfg::LJ_LIMIT) total_win_lj = WinH1Ops::Cfg::LJ_LIMIT;

			PC_SAFE_LOOP_BOUND(n_dom_sites, thread_idx == 0, data.gpu_log, domain_idx,
				lj_data.dom_spatial.layout.total_elements, DomOps::Cfg::LJ_LIMIT,
				core::log::LBS_BOND_FADE_SITES);
			for (int r = thread_idx; r < n_dom_sites; r += block_size)
			{
				const data_set::mol_scatter_ref own_ref = lj_data.dom_spatial.to_molecule[r];
				const uint8_t own_dir = own_ref.get_mol_ref().get_domain_dir();
				const int own_src_idx = domain_neighbors.neighbor_indices[own_dir];
				const data_set::Domain* own_src = data.get_domain(own_src_idx);
				if (lj::preparation::is_phantom_slot(domain_neighbors, own_dir, own_src)) continue;
				const int own_mol = own_ref.get_mol_ref().get_mol_idx();

				data_set::BondWorkspace* home_ws = data.workspaces.bond(own_src_idx);
				if (home_ws->front[own_mol] == 0) continue;   // not a front — skip

				const uint16_t own_win = lj_data.dom_spatial.to_win_spatial[r];
				const data_set::LjTypeLambda own_tl = lj_data.win_spatial.lj_type_lambda[own_win];
				const data_set::LJPotential own_pot = pal->potential[own_tl.lj_type];
				const data_set::LJBondScalars own_bs = pal->bond_scalars[own_tl.lj_type];
				const float2 own_pos = lj_data.win_spatial.position[own_win].to_float2();

				// The own catalog row's live tags (bonded check for the wall leg).
				const data_set::BondCatalog* catalog = data.domain_accessor.bond_catalog(own_src_idx);
				const int row = catalog->mol_to_sites[own_mol].start + own_ref.get_lj_id();
				const int cnt = min(static_cast<int>(catalog->partner_count[row]), ROW_SLOTS);
				uint32_t row_tags[ROW_SLOTS];
				for (int s = 0; s < cnt; ++s) row_tags[s] = catalog->partner_tag[row][s];

				float s_sum = 0.0f;

				// LJ leg (Д2: blind to bonds — ALL base-pairlist partners).
				const auto pack0 = lj_data.base_pairlist.partners[0][r];
				lj::pairlist::walk_pairlist(lj_data.base_pairlist, r, pack0,
					own_win, total_win_lj,
					[&](const uint16_t w)
					{
						const data_set::LjTypeLambda ntl = lj_data.win_spatial.lj_type_lambda[w];
						const lj::forces::LjPairParameters pp = lj::forces::get_pair_lj_parameters(
							own_pot, own_tl.lambda,
							pal->potential[ntl.lj_type], ntl.lambda);
						s_sum += 0.5f * lj::forces::compute_pair_potential(pp, own_pos,
							lj_data.win_spatial.position[w].to_float2());
					},
					[](const uint16_t) {});

				// Wall leg: wall-list partners inside r_e, UNBONDED only.
				const auto wall0 = bond_ws->wall_list.partners[0][r];
				lj::pairlist::walk_pairlist(bond_ws->wall_list, r, wall0,
					own_win, total_win_lj,
					[&](const uint16_t w)
					{
						const float2 npos = lj_data.win_spatial.position[w].to_float2();
						const float dx = own_pos.x - npos.x;
						const float dy = own_pos.y - npos.y;
						const float r2 = dx * dx + dy * dy;
						const data_set::LjTypeLambda ntl = lj_data.win_spatial.lj_type_lambda[w];
						const data_set::LJPotential npot = pal->potential[ntl.lj_type];
						const float sigma_ab = own_pot.get_sigma_half() + npot.get_sigma_half();
						const float r_e = bond_r_e(sigma_ab);
						if (r2 >= r_e * r_e) return;

						// bonded? — the partner's tag vs the own row's tags.
						const data_set::mol_lj_ref nref = lj_data.win_spatial.molecule_ref[w];
						const int n_src_idx = domain_neighbors.neighbor_indices[nref.get_domain_dir()];
						const data_set::Domain* n_src = data.get_domain(n_src_idx);
						if (lj::preparation::is_phantom_slot(domain_neighbors,
							nref.get_domain_dir(), n_src)) return;
						const uint32_t n_tag = data.domain_accessor.bond_catalog(n_src_idx)
							->bond_tag[nref.get_mol_idx()];
						for (int s = 0; s < cnt; ++s) {
							if (row_tags[s] == n_tag) return;   // bonded — the wall leg skips it
						}

						const data_set::LJBondScalars nbs = pal->bond_scalars[ntl.lj_type];
						const float eps_wall = own_bs.sqrt_w * nbs.sqrt_w;
						const float lambda = fminf(own_tl.lambda.get_index(), ntl.lambda.get_index());
#ifdef __CUDA_ARCH__
						const float rr = r2 * rsqrtf(fmaxf(r2, 1e-10f));
#else
						const float rr = sqrtf(r2);
#endif
						s_sum -= 0.5f * lambda * bond_u_wca(rr, sigma_ab, eps_wall);
					},
					[](const uint16_t) {});

				// Bond leg (Б′, NEW): −½·U_bond over THIS update's packs — the
				// exact mirror of the applied-force composition (order (б):
				// the bake rides after resolve, the packs are post-event). A
				// record the resolve put to sleep is absent here AND in the
				// force walk — never booked, never applied. No λ (maturity).
				const auto bond0 = bond_ws->pairlist.partners[0][r];
				lj::pairlist::walk_pairlist(bond_ws->pairlist, r, bond0,
					own_win, total_win_lj,
					[&](const uint16_t w)
					{
						const float2 npos = lj_data.win_spatial.position[w].to_float2();
						const float dx = own_pos.x - npos.x;
						const float dy = own_pos.y - npos.y;
						const float r2 = dx * dx + dy * dy;
						const data_set::LjTypeLambda ntl = lj_data.win_spatial.lj_type_lambda[w];
						const data_set::LJPotential npot = pal->potential[ntl.lj_type];
						const data_set::LJBondScalars nbs = pal->bond_scalars[ntl.lj_type];
						const BondPairScalars pair = combine_bond_pair(own_bs, nbs,
							own_pot.get_sigma_half(), npot.get_sigma_half());
#ifdef __CUDA_ARCH__
						const float rr = r2 > 0.0f ? r2 * rsqrtf(r2) : 0.0f;
#else
						const float rr = sqrtf(r2);
#endif
						s_sum -= 0.5f * bond_u_bond(rr, pair);
					},
					[](const uint16_t) {});

				if (s_sum != 0.0f) {
					const long long q = static_cast<long long>(
						s_sum * data_set::BOND_S_INV_QUANTUM);
					atomicAdd(reinterpret_cast<unsigned long long*>(&home_ws->s_q[own_mol]),
						static_cast<unsigned long long>(q));
				}
			}
		}
	};

	struct LiqHomeBakeOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal,
			DomOps::Cfg::MOLECULES_LIMIT>;

		static constexpr int BLOCK_SIZE = 256;
		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();
			data_set::Domain* domain = data.get_domain(domain_idx);
			if (domain == nullptr) return;
			data_set::BondCatalog* catalog = data.domain_accessor.bond_catalog(domain_idx);
			data_set::BondWorkspace* bond_ws = data.workspaces.bond(domain_idx);
			const data_set::CatalogTables& cat = data.lookup_tables.catalog;
			namespace ecfg = core::config::energy;

			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;
			const int count = min(static_cast<int>(domain->molecules_count),
				DomOps::Cfg::MOLECULES_LIMIT);

			constexpr float BASE_F = static_cast<float>(core::config::bondwca::P_BAND_BASE);
			constexpr float INV_BASE = 1.0f / BASE_F;

			for (int i = thread_idx; i < count; i += block_size) {
				if (bond_ws->front[i] == 0) continue;

				const uint16_t mol_type = domain->molecules.molecule_type_id[i].index();
				const data_set::LiqBounds bounds = cat.liq_bounds_of(mol_type);
				const data_set::e_int_t e0 = domain->molecules.e_int[i];
				// e0 > 0 here: e == 0 took the lazy-birth branch in pass 1.
				// Fronts are RAMP-ONLY (pass 1: the band branch never marks) —
				// all arithmetic below lives on the ramp scale [0, P_BAND_BASE].

				// S_i in energy units (int64-exact accumulation, decoded once).
				const float s_i = static_cast<float>(bond_ws->s_q[i])
					* data_set::BOND_S_QUANTUM;
				// The RAMP span in energy units = (1−BAND)·c·ΔT (plan §2.6).
				// Finite-window branch by construction: the saturating
				// encoding (bondable:false) pins liq at LIQ_FULL and can
				// never front.
				const float span_units = BASE_F / bounds.liq_scale * ecfg::E_INT_QUANTUM;

				// The latch (plan §2.6), INCREMENT FORM: liq_new = prev +
				// (f − prev)/max(1 + St, DENOM_MIN) — algebraically IDENTICAL
				// to the plan's (f + St·prev)/(1+St) on the interior (both
				// are the closed-form root of liq_new = f(e0 − S_i·Δliq); the
				// blend U is linear in liq, so this is the exact
				// self-consistent point, not a damping heuristic), but
				// FAITHFUL under the guard: the plan's ratio form, with the
				// denominator guarded alone, steps AGAINST the drive when
				// 1 + St < DENOM_MIN (measured on the Ф5 reheat: the weight
				// slammed prev→0→1 across two updates, a force spike and a
				// booked absurdity). The increment form is what the plan's
				// PROSE specifies — «гард ограничивает УСИЛЕНИЕ ×4/апдейт»:
				// the response to the drive (f − prev), gain-capped, always
				// TOWARD the target. St/(1+St) < 1 kills ringing structurally
				// for S_i > 0; the S_i < 0 click resolves over a few
				// gain-capped updates instead of one unstable jump.
				const float liq_prev = static_cast<float>(catalog->liq[i]) * INV_BASE;
				const float f_raw = (static_cast<float>(e0) - bounds.e_low_raw) * bounds.liq_scale;
				// The target clamps at the base (the boundary-stop rule): the
				// ramp books exactly up to weight 1, never past it.
				const float f_liq = fminf(fmaxf(f_raw, 0.0f), BASE_F) * INV_BASE;
				const float st = s_i / span_units;
				const float denom = fmaxf(1.0f + st,
					core::config::bondwca::BOND_LATCH_DENOM_MIN);
				const float liq_new = fminf(fmaxf(
					liq_prev + (f_liq - liq_prev) / denom, 0.0f), 1.0f);

				// INTEGER-FIRST booking (владелец 2026-07-27, В3): the integer
				// payment is decided first; the stored liq is then DERIVED
				// from the post-payment e by the same f the gates/tests use —
				// the stored (liq, e) pair is consistent on the integer grid
				// by construction. The rounding of the payment (≤ ½ quantum
				// per booked step) lands in the step's SIZE, never in a
				// stored-pair inconsistency.
				const float de_units = -s_i * (liq_new - liq_prev);
				const long long de_q = llrintf(de_units * ecfg::E_INT_INV_QUANTUM);

				data_set::e_int_t e_new;
				bool stalled = false;
				if (de_q >= 0) {
					const unsigned long long sum = static_cast<unsigned long long>(e0)
						+ static_cast<unsigned long long>(de_q);
					e_new = (sum > 0xFFFFFFFFull) ? 0xFFFFFFFFu
						: static_cast<data_set::e_int_t>(sum);
					if (sum > 0xFFFFFFFFull) {
						data.gpu_log.push_fields(core::log::BOND_EINT_SATURATE,
							data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
							static_cast<uint32_t>(i),
							static_cast<uint32_t>(de_q), 0u);
					}
				} else {
					const unsigned long long need = static_cast<unsigned long long>(-de_q);
					if (need < e0) {
						// Payable: the floor e ≥ 1 quantum holds (need < e0).
						e_new = e0 - static_cast<data_set::e_int_t>(need);
					} else {
						// THE STALL (the Д10 clamp is DEAD — Б′): the step is
						// DEFERRED, not injected. Pay down to the 1-quantum
						// floor (never to zero — the lazy-birth ambiguity, В2),
						// move liq by exactly the paid fraction, keep the debt.
						// It re-fronts every update and completes when energy
						// arrives; nothing feeds u_fade_shortfall — the column
						// must stay identically 0.
						stalled = true;
						const uint32_t pay = e0 - 1u;
						e_new = 1u;
						if (pay > 0u) {
							const float dliq_paid =
								(static_cast<float>(pay) * ecfg::E_INT_QUANTUM) / s_i;
							int p_new = static_cast<int>(catalog->liq[i])
								+ __float2int_rz(dliq_paid * BASE_F);
							p_new = min(core::config::bondwca::P_BAND_BASE, max(0, p_new));
							catalog->liq[i] = static_cast<data_set::liq_t>(p_new);
							data.gpu_log.push_fields(core::log::BOND_PHASE_STALL,
								data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
								static_cast<uint32_t>(i),
								static_cast<uint32_t>(need - pay),   // unpaid quanta (deferred)
								static_cast<uint32_t>(liq_new * BASE_F));
						}
						// pay == 0 (e0 == 1): nothing bookable — silent, state
						// unchanged, retried next update.
					}
				}

				if (!stalled) {
					// The integer-first store under the SEGMENT RULE (Ф5 —
					// found by the L4 identity gate): f(e_after) equals the
					// latch solution ONLY on the interior (the Ф4 algebra);
					// when the target or the solution is CLAMPED (the band
					// door mid-window, the window edges, the DENOM guard),
					// f(e_after) diverges from the PAID position and storing
					// it would teleport the weight for free (measured: the
					// bonded population heating through the door released
					// the bond→LJ swap unpaid, +10k units/record on the
					// reheat). The store therefore may not leave the segment
					// the booking paid for, [liq_prev, liq_new] ± the
					// payment-rounding slack (½ e-quantum in p16); inside it
					// f(e_after) is stored verbatim — the D2 identity and
					// the Ф4 interior behavior stand bit-for-bit.
					const int p_f = min(static_cast<int>(liq_from_e(bounds, e_new)),
						core::config::bondwca::P_BAND_BASE);
					const int p_prev_i = static_cast<int>(catalog->liq[i]);
					const int p_latch = __float2int_rz(liq_new * BASE_F);
					const int slack = __float2int_rz(bounds.liq_scale) + 2;
					const int lo = min(p_prev_i, p_latch) - slack;
					const int hi = max(p_prev_i, p_latch) + slack;
					int p_store = min(hi, max(lo, p_f));
					p_store = min(core::config::bondwca::P_BAND_BASE, max(0, p_store));
					catalog->liq[i] = static_cast<data_set::liq_t>(p_store);
				}
				domain->molecules.e_int[i] = e_new;
			}
		}
	};

	// The distributor: the window plane value = the peer-read persistent liq.
	// Phantom slots keep the deterministic 0. The ONLY plane fill of the
	// update (order (б)): pre-bake consumers peer-read the catalogs instead.
	struct LiqDistributeOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal>;

		static constexpr int BLOCK_SIZE = 256;
		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();
			data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);
			data_set::LJWorkspace& lj_data = domain_workspace->lj_data;
			const igw::DomainNeighbors& domain_neighbors = data.domains_neighbors[domain_idx];
			data_set::liq_t* liq_plane = data.workspaces.bond(domain_idx)->liq;

			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;
			const int total_lj = lj_data.win_spatial.layout.total_elements;

			PC_SAFE_LOOP_BOUND(n_lj, thread_idx == 0, data.gpu_log, domain_idx,
				total_lj, WinH1Ops::Cfg::LJ_LIMIT, core::log::LBS_LIQ_BAKE);
			for (int spatial_idx = thread_idx; spatial_idx < n_lj; spatial_idx += block_size)
			{
				const data_set::mol_lj_ref lj_site_ref = lj_data.win_spatial.molecule_ref[spatial_idx];
				const uint8_t domain_direction = lj_site_ref.get_domain_dir();
				const int source_domain_idx = domain_neighbors.neighbor_indices[domain_direction];
				const data_set::Domain* source_domain = data.get_domain(source_domain_idx);
				if (lj::preparation::is_phantom_slot(domain_neighbors, domain_direction, source_domain)) {
					liq_plane[spatial_idx] = 0;   // deterministic value, never consumed
					continue;
				}
				liq_plane[spatial_idx] = data.domain_accessor.bond_catalog(source_domain_idx)
					->liq[lj_site_ref.get_mol_idx()];
			}
		}
	};
}
