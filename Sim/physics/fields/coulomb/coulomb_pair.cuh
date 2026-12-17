#pragma once

#include <cuda_runtime.h>
#include "core/domain_offset.h"
#include <cooperative_groups.h>
#include "physics/fields/fields_state.h"
#include "physics/kernel_data_set.h"
#include "physics/helpers/acceleration_helpers.cuh"
#include "physics/physics_aliases.h"
#include "physics/lj/prep/lj_site_geometry.cuh"
#include "physics/lj/pairlist/pairlist_walk.cuh"
#include "physics/fields/coulomb/coulomb_charge_sites.cuh"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "core/configs/fields_config.h"

namespace particle_craft::physics_engine::fields
{
	namespace cg = cooperative_groups;

	// ========================================================================
	// Coulomb interaction kernel (every narrow iteration) — the
	// LJInteractionOperation image:
	//  - FUSED grid-tier cache apply (saves a launch per iteration, D4b);
	//  - window positions recomputed straight into shared from the molecule
	//    poses (the fused-LJ stage-1b scheme — the global win_pos array is
	//    neither read nor written inside the narrow loop) + charge staging;
	//  - per-site pair forces over the packed ChargePairList via the shared
	//    walk_pairlist (OOB silent — the pairlist build logs encode drops);
	//  - per-molecule warp aggregation (cg::labeled_partition + shfl reduce),
	//    ONE encode_accel atomic set per molecule warp-fragment.
	// F = PREF·q_i·q_j·S(r)·r̂ / max(r, cap)² — the G6 distance cap kills the
	// singularity; S(r) is the complement of the grid table's switch (§3.4).
	// Same-molecule pairs are excluded at the pairlist build.
	// ========================================================================

	static constexpr int COULOMB_PAIR_BLOCK_SIZE = 512;
	// Register budget hint (the LJ config): 512 x 3 = 48 warps = the SM
	// ceiling. The simplified staging (32-bit quantized positions + fp16
	// charges = 6 B/site, ~21 KB) fits the 3-blocks/SM shared budget.
	static constexpr int COULOMB_PAIR_MIN_BLOCKS_PER_SM = 3;

	using CoulombPairShmem = SharedLayout<
		Slot<data_set::lj_pos_t, core::config::fields::CHARGE_WIN_LIMIT>,     // 0: sh_pos (32-bit quantized)
		Slot<data_set::ChargeLambda, core::config::fields::CHARGE_WIN_LIMIT>, // 1: sh_ql (fp16 charge + λ)
		Slot<data_set::Domain*, igw::directions::COUNT>>;                     // 2: sh_domains
	static constexpr size_t COULOMB_PAIR_SHMEM_BYTES = CoulombPairShmem::BYTES;

	// Device complement of field_kernel_table.h's coulomb_pair_switch.
	__device__ __forceinline__
	float coulomb_switch_device(const float r, const float r_pair) {
		const float r0 = r_pair * core::config::fields::COULOMB_SWITCH_START_FRACTION;
		if (r <= r0) return 1.0f;
		if (r >= r_pair) return 0.0f;
		const float t = (r - r0) / (r_pair - r0);
		return 1.0f - t * t * (3.0f - 2.0f * t);
	}

	// ========================================================================
	// compute_coulomb_pair_potential — the EXACT primitive of the applied pair
	// force above (energymeter v1.5, the lj_force_math.cuh P2 precedent: the
	// primitive<->force mirror contract lives NEXT to the force). MIRROR
	// CONTRACT: any change to the force law in coulomb_interaction_kernel MUST
	// be mirrored here; the meter's u_coulomb pair share is honest only while
	// U' == −F holds. Mirrored pieces, per unit λ·PREF·q_i·q_j:
	//   - the switch S(r) (evaluated at the REAL r, like the force);
	//   - the G6 distance cap: below `cap` the force magnitude is S(r)/cap² —
	//     the primitive continues with the flat denominator, NOT the 1/r book;
	//   - U(r ≥ r_pair) = 0 (the force's early-out — continuous, S(r_pair)=0).
	// Closed form: on [r0, r_pair] S(s) expands to a cubic a0+a1·s+a2·s²+a3·s³,
	// so ∫S/s² = −a0/s + a1·ln s + a2·s + a3·s²/2 and ∫S = the quartic. Host-
	// callable — the phi host unit cross-checks it against independent
	// integration. λ and the charges multiply OUTSIDE (meter bookkeeping).
	// ========================================================================
	__host__ __device__ __forceinline__
	float coulomb_pair_potential_unit(const float r, const float r_pair)
	{
		namespace cfg = core::config::fields;
		if (r >= r_pair) return 0.0f;
		const float cap = cfg::MIN_COULOMB_DISTANCE;
		const float r0 = r_pair * cfg::COULOMB_SWITCH_START_FRACTION;
		const float w = r_pair - r0;
		const float inv_w2 = 1.0f / (w * w);
		const float inv_w3 = inv_w2 / w;
		const float a0 = 1.0f - 3.0f * r0 * r0 * inv_w2 - 2.0f * r0 * r0 * r0 * inv_w3;
		const float a1 = 6.0f * r0 * inv_w2 + 6.0f * r0 * r0 * inv_w3;
		const float a2 = -3.0f * inv_w2 - 6.0f * r0 * inv_w3;
		const float a3 = 2.0f * inv_w3;
		const auto H = [&](const float s) {   // ∫S/s² on [r0, r_pair]
			return -a0 / s + a1 * logf(s) + a2 * s + 0.5f * a3 * s * s;
		};
		const auto A = [&](const float s) {   // ∫S on [r0, r_pair]
			return a0 * s + 0.5f * a1 * s * s + (a2 / 3.0f) * s * s * s
			     + 0.25f * a3 * s * s * s * s;
		};

		float u = 0.0f;
		// 1/s² zone [max(r, cap), r_pair], split at r0 (S = 1 below).
		const float lo = fmaxf(r, cap);
		if (lo < r_pair) {
			const float m = fminf(fmaxf(lo, r0), r_pair);
			if (lo < r0) u += 1.0f / lo - 1.0f / fminf(r0, r_pair);
			if (m < r_pair) u += H(r_pair) - H(m);
		}
		// Flat-denominator zone [r, min(cap, r_pair)): |F| = S(s)/cap².
		if (r < cap) {
			const float hi = fminf(cap, r_pair);
			const float s1 = fminf(hi, r0);
			float num = fmaxf(s1 - r, 0.0f);      // S = 1 stretch
			if (hi > r0) num += A(hi) - A(fmaxf(r, r0));
			u += num / (cap * cap);
		}
		return u;
	}

	static __global__ void __launch_bounds__(COULOMB_PAIR_BLOCK_SIZE, COULOMB_PAIR_MIN_BLOCKS_PER_SM)
	coulomb_interaction_kernel(
		KernelDataSet data,
		const float2* __restrict__ charge_rel_pos,
		const float*  __restrict__ inv_mass,
		const float*  __restrict__ inv_moi,
		const float r_pair,
		const FieldGridDesc grid,
		igw::DomainOffsets** offsets,
		const int domains_count)
	{
		namespace cfg = core::config::fields;
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::CoulombWorkspace& ws = *data.workspaces.coulomb(domain_idx);
		const igw::DomainNeighbors& neighbors = data.domains_neighbors[domain_idx];

		const int thread_idx = threadIdx.x;
		const int block_size = blockDim.x;

		// FUSED grid-tier cache apply (per-molecule, own domain only, D4b).
		{
			data_set::Domain* domain = data.get_domain(domain_idx);
			const int2 dom = offsets[domain_idx]->domain_offset;
			if (domain != nullptr && grid.contains_domain(dom)) {
				const int n = static_cast<int>(domain->molecules_count);
				for (int i = thread_idx; i < n; i += block_size) {
					// D2: mechanical fixed-point conversion through the shared
					// encode helpers (the Coulomb module's own determinization
					// beyond the canonical window is the Phase F follow-up).
					const int2 q = encode_accel(ws.mol_cache_lin[i]);
					domain->molecules.acceleration_x[i] += q.x;
					domain->molecules.acceleration_y[i] += q.y;
					domain->molecules.angular_acceleration[i] +=
						encode_ang_accel(ws.mol_cache_ang[i]);
				}
			}
		}
		if (ws.dom_count == 0) return;

		extern __shared__ char shared_mem[];
		auto* sh_pos = CoulombPairShmem::get<0>(shared_mem);
		auto* sh_ql = CoulombPairShmem::get<1>(shared_mem);
		auto* sh_domains = CoulombPairShmem::get<2>(shared_mem);

		if (thread_idx < igw::directions::COUNT) {
			sh_domains[thread_idx] =
				data.get_domain(neighbors.neighbor_indices[thread_idx]);
		}
		__syncthreads();

		// STAGE 1 (fused positions): recompute every window site's position
		// from its (moving) molecule straight into shared — the pair forces
		// track the integrator (G5) — together with the charges.
		data_set::ChargeSpDataH1& win = ws.win_spatial;
		const int win_count = (win.layout.total_elements < cfg::CHARGE_WIN_LIMIT)
			? win.layout.total_elements : cfg::CHARGE_WIN_LIMIT;
		for (int i = thread_idx; i < win_count; i += block_size) {
			const data_set::mol_lj_ref site_ref = win.molecule_ref[i];
			const uint8_t dir = site_ref.get_domain_dir();
			const data_set::Domain* source =
				neighbors.has_neighbor[dir] ? sh_domains[dir] : nullptr;
			data_set::lj_pos_t p;
			if (source == nullptr) {
				p = lj::preparation::phantom_park_position();
			} else {
				const uint16_t mol_idx = site_ref.get_mol_idx();
				const uint16_t mol_type = source->molecules.molecule_type_id[mol_idx].index();
				const lj::preparation::MoleculePose pose =
					lj::preparation::fetch_molecule_pose(source, mol_idx, dir, mol_type);   // pose only: the charge tables are GLOBAL-type indexed
				const float2 rel = charge_rel_pos[
					mol_type * core::config::validation::CHARGES_PER_MOLECULE_LIMIT
					+ site_ref.get_lj_id()];
				p = data_set::lj_pos_t(lj::preparation::lj_site_position(pose, rel));
			}
			sh_pos[i] = p;
			sh_ql[i] = win.charge_lambda[i];
		}
		__syncthreads();

		// STAGE 2: pair forces + per-molecule warp aggregation.
		const float cap_sq = cfg::MIN_COULOMB_DISTANCE * cfg::MIN_COULOMB_DISTANCE;
		const float r_pair_sq = r_pair * r_pair;

		cg::thread_block_tile<32> warp = cg::tiled_partition<32>(cg::this_thread_block());
		// Inactive-lane sentinel (the fused-LJ mechanics): 0xF is never a real
		// domain direction, so the labeled_partition key cannot collide with an
		// active molecule and the representative rejects the group by dir alone.
		static constexpr uint8_t INACTIVE_DIR = 0xF;
		const data_set::mol_lj_ref INACTIVE_REF =
			data_set::mol_lj_ref(data_set::mol_ref(INACTIVE_DIR, 0), 0);

		const int dom_count = ws.dom_count;
		const int iters = (dom_count + block_size - 1) / block_size;
		const int t_end = iters * block_size;

		for (int t = thread_idx; t < t_end; t += block_size)
		{
			float2 total_force = make_float2(0.0f, 0.0f);
			float torque = 0.0f;
			data_set::mol_lj_ref site_ref = INACTIVE_REF;

			if (t < dom_count)
			{
				// Pack-0 hoist (depends only on t) — the LJ scheduling pattern.
				auto packed_neighbors = ws.charge_pairlist.partners[0][t];
				const uint16_t win_idx = ws.dom_to_win[t];
				site_ref = win.molecule_ref[win_idx];

				const float2 pos = sh_pos[win_idx].to_float2();
				// PREF·q_i and λᵢ hoisted out of the pair loop.
				const data_set::ChargeLambda my_ql = sh_ql[win_idx];
				const float pref_qi = cfg::COULOMB_PREFACTOR * __half2float(my_ql.charge);
				const float my_lambda = my_ql.lambda.get_index();

				lj::pairlist::walk_pairlist(ws.charge_pairlist, t,
					packed_neighbors, win_idx, win_count,
					[&](const uint16_t j)
					{
						const float2 jp = sh_pos[j].to_float2();
						const float dx = pos.x - jp.x;
						const float dy = pos.y - jp.y;
						const float r_sq = dx * dx + dy * dy;
						if (r_sq > r_pair_sq) return;   // pairlist skin margin
						const float r = sqrtf(r_sq);
						const float s = coulomb_switch_device(r, r_pair);
						if (s <= 0.0f) return;
						// λ-lifecycle: min(λᵢ, λⱼ) soft-intro pair combination —
						// the EXACT LJ rule (get_pair_lj_parameters); mature
						// pairs are bit-exact ×1.0 (get_index fast path).
						const data_set::ChargeLambda jq = sh_ql[j];
						const float pair_lambda = fminf(my_lambda, jq.lambda.get_index());
						// Direction from the REAL separation, magnitude from the
						// capped distance (G6): a coincident pair keeps a bounded,
						// well-defined force along whatever offset remains.
						const float r_eff_sq = fmaxf(r_sq, cap_sq);
						const float inv_r = rsqrtf(fmaxf(r_sq, 1e-10f));
						const float magnitude = pair_lambda * pref_qi
							* __half2float(jq.charge) * s / r_eff_sq;
						total_force.x += magnitude * dx * inv_r;
						total_force.y += magnitude * dy * inv_r;
					},
					[](const uint16_t) {});   // OOB: the pairlist build logs drops

				// Torque contribution (rotating multi-charge molecules only —
				// single-charge ions carry inv_moi == 0 and skip the pose reads).
				{
					const data_set::Domain* src = sh_domains[site_ref.get_domain_dir()];
					const uint16_t mol_idx = site_ref.get_mol_idx();
					const uint16_t mol_type = src->molecules.molecule_type_id[mol_idx].index();
					if (inv_moi[mol_type] != 0.0f) {
						const data_set::orient_t orient = src->molecules.orientation[mol_idx];
						const float2 cs = orient.cos_sin();
						const float2 rel = charge_rel_pos[
							mol_type * core::config::validation::CHARGES_PER_MOLECULE_LIMIT
							+ site_ref.get_lj_id()];
						const float rx = rel.x * cs.x - rel.y * cs.y;
						const float ry = rel.x * cs.y + rel.y * cs.x;
						torque = rx * total_force.y - ry * total_force.x;
					}
				}
			}

			// Warp aggregation over same-molecule lanes (whole 32-lane tile —
			// see LJInteractionOperation for the labeled_partition rationale).
			const uint32_t mol_key = static_cast<uint32_t>(site_ref.get_mol_ref().get_raw());
			cg::coalesced_group group = cg::labeled_partition(warp, mol_key);
			const int grp_rank = group.thread_rank();
			const int grp_size = group.size();
			float sum_fx = total_force.x;
			float sum_fy = total_force.y;
			float sum_tq = torque;
			for (int off = 1; off < grp_size; off <<= 1) {
				const bool acc = (grp_rank + off < grp_size);
				float o;
				o = group.shfl_down(sum_fx, off); if (acc) sum_fx += o;
				o = group.shfl_down(sum_fy, off); if (acc) sum_fy += o;
				o = group.shfl_down(sum_tq, off); if (acc) sum_tq += o;
			}

			if (grp_rank == 0 && site_ref.get_domain_dir() != INACTIVE_DIR) {
				data_set::Domain* source = sh_domains[site_ref.get_domain_dir()];
				const uint16_t mol_idx = site_ref.get_mol_idx();
				const uint16_t mol_type = source->molecules.molecule_type_id[mol_idx].index();
				const float im = inv_mass[mol_type];
				const int2 q_acc = encode_accel(make_float2(sum_fx * im, sum_fy * im));
				atomicAdd(&source->molecules.acceleration_x[mol_idx], q_acc.x);
				atomicAdd(&source->molecules.acceleration_y[mol_idx], q_acc.y);
				const float imoi = inv_moi[mol_type];
				if (imoi != 0.0f) {
					atomicAdd(&source->molecules.angular_acceleration[mol_idx],
						encode_ang_accel(sum_tq * imoi));
				}
			}
		}
	}
}
