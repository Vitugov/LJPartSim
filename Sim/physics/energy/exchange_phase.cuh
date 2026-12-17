#pragma once

#include <cuda_runtime.h>
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/collisions/collision_format.cuh"
#include "physics/energy/exchange_state.h"
#include "physics/helpers/frozen_skin.cuh"
#include "physics/helpers/acceleration_helpers.cuh"
#include "core/configs/energy_config.h"
#include "core/configs/physics_config.h"
#include "core/configs/domains_config.h"
#include "gcore/cuda_error_check.h"
#include <nvtx3/nvtx3.hpp>

namespace particle_craft::physics_engine::energy
{
	// ========================================================================
	// X1/X2 — the buffer<->kinetics exchange (E2, energy design §4.2/§4.3,
	// §5.1). Runs at the update HEAD between the K1 notes and the K2 reaction
	// decision: the cycle then integrates POST-exchange velocities and K2
	// sees the post-exchange world (its gate is buffer-inclusive, so the
	// verdict is exchange-invariant by construction).
	//
	// X1 (decide) is READ-ONLY over the bodies: it validates mutuality on
	// the shared K1 notes, applies the exchange filters, computes the WHOLE
	// transaction and writes only its OWN molecule's scratch slot. X2
	// (apply) writes velocity + e_int of OWN molecules from that scratch.
	// The split exists because X-apply writes the very velocities a fused
	// kernel would still be reading across blocks (phase contracts §3,
	// compute/apply split); the kernel boundary on the stream is the barrier.
	//
	// CROSS-SEAM BIT-IDENTITY — both owners of a mutual pair compute the
	// SAME transaction from the SAME reads, each applying its own half.
	// Every expression below is sign-symmetric under the self/partner swap
	// (IEEE negation is exact), given two written-in-stone templates:
	//   axis:  d = (r_partner_ownerlocal − r_self_ownerlocal) + dir·(W,H)
	//          — locals subtracted FIRST, the offset added AFTER (any other
	//          grouping breaks exact negation across the seam);
	//   sums:  E_i + E_j as an INTEGER add (commutative), μ from the
	//          commutative inverse-mass sum, v_n via products of jointly
	//          negated factors.
	// The buffer deltas are truncated toward zero and clamped per-buffer
	// independently (each against its own balance/cap-room) — deterministic
	// with no cross-buffer ordering; the kinetic side receives EXACTLY
	// −(δ_i + δ_j)·quantum, so the pair ledger is integer-exact (§3.3; this
	// resolves design open question 2).
	//
	// Physics per §4.2 (amended 2026-07-14): relaxation of {K_n, E_i, E_j}
	// toward the 1:c:c equipartition by a β-step, NO SIGN RULE. The transfer
	// direction is set by the relaxation alone (K_n vs the target) and is
	// phase-EVEN — K_n = ½μv_n² is blind to approach/separation. The
	// original sign rule (release only while separating) FORCED the transfer
	// sign to follow the collision phase and was thereby the sole engine of
	// the A·β heating floor (+8.7%/hour at β = 0.5; the sync/narrow/drag/
	// LA/OU ladder in the worklog): removing it under the synchronized
	// frame leaves +0.5%/hour — the off-baseline noise level — while the
	// stationary share stays on the self-referential ideal and the pair's
	// buffer↔buffer channel opens (the rule used to choke it). Diagnostic
	// (betascan): the bare no-rule impulse WITHOUT the sync frame pumps
	// NEGATIVE — the rule used to overpower a natural cooling correlation
	// with a stronger heating one; the sync frame kills both. The overlap
	// insurance the rule once provided (release while approaching) now
	// rides the v_cap/ε_max clamps. Caps (§4.3) shrink the step by a
	// common factor s (a smaller effective β) — nothing is lost to a cap.
	// ========================================================================

	static constexpr int EXCHANGE_BLOCK_SIZE = 128;


	static __global__ void exchange_decide_kernel(
		KernelDataSet data,
		ExchangeTickInput tick,
		const int domains_count)
	{
		namespace ecfg = core::config::energy;
		namespace collisions = physics_engine::collisions;
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = data.get_domain(domain_idx);
		if (domain == nullptr) return;
		data_set::LJWorkspace& lj_data =
			data.workspaces.workspace(domain_idx)->lj_data;
		const igw::DomainNeighbors& neighbors = data.domains_neighbors[domain_idx];

		__shared__ const data_set::Domain* sh_domains[igw::directions::COUNT];
		__shared__ const uint32_t* sh_notes[igw::directions::COUNT];
		__shared__ uint32_t sh_masks[igw::directions::COUNT];
		if (threadIdx.x < igw::directions::COUNT) {
			const bool has = neighbors.has_neighbor[threadIdx.x];
			const int n_idx = neighbors.neighbor_indices[threadIdx.x];
			sh_domains[threadIdx.x] = has ? data.get_domain(n_idx) : nullptr;
			sh_notes[threadIdx.x] = has
				? data.workspaces.workspace(n_idx)->lj_data.collision_notes
				: nullptr;
			sh_masks[threadIdx.x] = has
				? frozen_skin::build_side_mask(data.domains_neighbors[n_idx],
					data.open_boundary)
				: 0u;
		}
		__syncthreads();

		const int limit = core::config::molecules::PER_DOMAIN_LIMIT;
		int count = static_cast<int>(domain->molecules_count);
		if (count > limit) count = limit;
		const uint32_t my_mask = sh_masks[igw::directions::SELF];
		const float dom_w = core::config::domains::WIDTH_F;
		const float dom_h = core::config::domains::HEIGHT_F;

		for (int i = threadIdx.x; i < count; i += blockDim.x)
		{
			lj_data.exch_apply[i] = 0;   // unconditional default — no memset pass

			// ---- self filters: non-frozen + mature + non-mech (tracked) ----
			const float2 my_pos = domain->molecules.position[i];
			const data_set::MolType my_word = domain->molecules.molecule_type_id[i];
			if (frozen_skin::is_frozen_position(my_mask, my_pos)) continue;
			// §8b — BEHAVIOR CHANGED 2026-07-30 (owner): mech payloads are
			// buffer-inert ALWAYS. The old filter read bit A, whose meaning
			// drifted with the mech-v2 reaction parity to "not my turn THIS
			// update": every update exactly ONE twin passed and took a
			// one-sided velocity kick from its own layer's contacts — the
			// free-DOF twin-drift engine (ICE worklog Э4.3; BodyResolve mixes
			// accumulators only, nothing reconciles velocities). tracked_id is
			// the honest marker (production writer: mech only). Deliberate
			// widening: ANY tracked molecule is exchange-inert — same
			// two-sided semantics as the frozen-skin filter one line up, so a
			// partner noted on a payload skips its update too (no fallback).
			if (domain->molecules.tracked_id[i] != 0) continue;
			if (!ecfg::IMMATURE_MOLECULES_EXCHANGE
				&& domain->molecules.lambda[i].is_active()) continue;

			const uint32_t note = lj_data.collision_notes[i];
			if (note == collisions::NOTE_NONE) continue;
			const data_set::mol_ref pref =
				data_set::mol_ref::from_raw(collisions::note_ref16(note));
			const uint8_t dir = pref.get_domain_dir();
			const uint16_t n_slot = pref.get_mol_idx();
			const data_set::Domain* nd = sh_domains[dir];
			const uint32_t* n_notes = sh_notes[dir];
			if (nd == nullptr || n_notes == nullptr) continue;

			// ---- mutuality on the shared K1 substrate (checked independently
			// of K2 — the isolation price, plan v2 §10 amendment) ----
			const uint32_t n_note = n_notes[n_slot];
			const uint16_t expected_back = data_set::mol_ref(
				igw::directions::opposite_idx(dir),
				static_cast<uint16_t>(i)).get_raw();
			if (n_note == collisions::NOTE_NONE
				|| collisions::note_ref16(n_note) != expected_back) continue;

			// ---- partner filters (both sides evaluate both — symmetric) ----
			const float2 n_pos = nd->molecules.position[n_slot];
			const data_set::MolType n_word = nd->molecules.molecule_type_id[n_slot];
			if (frozen_skin::is_frozen_position(sh_masks[dir], n_pos)) continue;
			// §8b, 2026-07-30: tracked (mech) marker — see the self filter.
			if (nd->molecules.tracked_id[n_slot] != 0) continue;
			if (!ecfg::IMMATURE_MOLECULES_EXCHANGE
				&& nd->molecules.lambda[n_slot].is_active()) continue;


			// ---- the transaction (canonical templates, see header) ----
			// LOAD-BEARING GROUPING (phase contracts §6): the cross-domain
			// bit-identity of the transaction rests on the exact IEEE
			// negation of EXACTLY this order — owner-local positions
			// subtracted FIRST, the integer-exact seam offset added AFTER.
			// Any regrouping (e.g. offsetting one operand before the
			// subtraction) rounds differently on the two sides of the seam
			// and silently splits the pair's integers. Tripwire: the seam
			// leg of `SimTests.exe energyledger`.
			const auto dvi = igw::directions::vec_from_idx(dir);
			const float2 off = make_float2(dvi.x * dom_w, dvi.y * dom_h);
			const float2 dr0 = make_float2(n_pos.x - my_pos.x, n_pos.y - my_pos.y);
			const float2 d = make_float2(dr0.x + off.x, dr0.y + off.y);
			const float len2 = d.x * d.x + d.y * d.y;
			if (len2 < core::config::physics::MIN_DISTANCE_SQ) continue;
			const float inv_len = rsqrtf(len2);
			const float2 n_axis = make_float2(d.x * inv_len, d.y * inv_len);

			const float2 my_vel = domain->molecules.velocity[i];
			const float2 n_vel = nd->molecules.velocity[n_slot];
			float v_n = (n_vel.x - my_vel.x) * n_axis.x
				+ (n_vel.y - my_vel.y) * n_axis.y;

			// Synchronized frame — PRODUCTION ON (owner acceptance
			// 2026-07-13; tick.sync_frame = 0 only for betascan A/B runs):
			// kick-drift velocities are at t-1/2 while positions (and the
			// sign rule's geometry) are at t — the mixed-time impulse
			// correlates with the contact force and pumps numerical heat
			// (betascan: x33 KE/hour at beta = 0.5; killed x118-129 here).
			// Correct the RADIAL velocity to the integer-time frame
			// analytically: v_n += (dt/2)·(a_n − a_my)·n̂ from the SURVIVING
			// D2 accumulators (payload through sort/transfer). EXACT since
			// the loop rotation (ж) (2026-08-05, docs/loop_rotation_plan.md):
			// the update ends with a force pass over the final x(t), so the
			// boundary-resident accumulators are a(x(t)) — the reconstruction
			// v(t) = v(t−dt/2) + (dt/2)·a(t) is the same half-kick the next
			// narrow iteration performs. (Pre-rotation they carried a(x(t−dt))
			// — stale by one substep; that O(dt²) residual was the B·β leak,
			// handoff §2.) The applied impulse dp below stays a plain
			// velocity delta — frame-independent; gravity cancels in the
			// difference. Seam bit-identity: both differences negate exactly
			// under the self/partner swap while n̂ flips — the correction is
			// the same value on both sides (the dr0/off template above).
			// FALSIFIED ALTERNATIVES (stale-sync hunt, bonddrift 2500,
			// %kick/360k on eb2000_cold/eb16700_cold; prod = 411/4166,
			// sync OFF = 4928/5314):
			//  - 2026-08-04, anchor the VELOCITY backward to t−dt (`-=`,
			//    exact from the exact-for-t−dt accumulators): 13094/17725 —
			//    ×3 WORSE than OFF. Do not flip this sign again.
			//  - 2026-08-05, anchor the AXIS at the half-step (back-drift
			//    d −= (dt/2)·Δv, no accumulator reads): 4931/5316 ≡ OFF to
			//    noise — the axis rotates only O(dt²) per substep, so OFF
			//    already IS the half-step frame; axis timing is irrelevant.
			// The healing power of this correction is in sampling the
			// radial KINETICS at the integer instant (half-step K_n is
			// biased by O((ω·dt)²) — the B·β leak term); it degraded where
			// the stored a decorrelated from a(t) (stiff pairs, ω·dt ≳ 1:
			// healing ×1.28 vs ×12 soft). CURE SHIPPED = the loop rotation
			// (ж): fresh a(t) resident at the boundary for free
			// (docs/exchange_stale_leak_handoff.md §3/§6a/§6b/§6c).
			if (tick.sync_frame != 0) {
				const float2 a_my = clamp_acceleration(decode_accel(make_int2(
					domain->molecules.acceleration_x[i],
					domain->molecules.acceleration_y[i])),
					data.gpu_log, static_cast<uint32_t>(domain_idx),
					static_cast<uint32_t>(i));
				// Log attribution: the partner's OWN domain index (dir != SELF
				// implies has_neighbor — the mutual path already checked nd).
				const float2 a_n = clamp_acceleration(decode_accel(make_int2(
					nd->molecules.acceleration_x[n_slot],
					nd->molecules.acceleration_y[n_slot])),
					data.gpu_log,
					static_cast<uint32_t>(neighbors.neighbor_indices[dir]),
					static_cast<uint32_t>(n_slot));
				const float dax = a_n.x - a_my.x;
				const float day = a_n.y - a_my.y;
				v_n += (0.5f * core::config::base::TIME_STEP)
					* (dax * n_axis.x + day * n_axis.y);
			}

			const float inv_m_my = data.lookup_tables.catalog.inv_mass_of(my_word.index());
			const float inv_m_n = data.lookup_tables.catalog.inv_mass_of(n_word.index());
			const float inv_mu = inv_m_my + inv_m_n;   // commutative — symmetric
			const float mu = 1.0f / inv_mu;
			const float k_n = 0.5f * mu * v_n * v_n;

			const uint32_t my_e = domain->molecules.e_int[i];
			const uint32_t n_e = nd->molecules.e_int[n_slot];
			const unsigned long long e_sum =
				static_cast<unsigned long long>(my_e) + n_e;   // integer — symmetric
			const float s_total = k_n
				+ static_cast<float>(e_sum) * ecfg::E_INT_QUANTUM;

			// Per-molecule c (catalog v3): relaxation toward the 1 : c_i : c_j
			// equipartition. LOAD-BEARING GROUPING (the dr0/off discipline
			// extended to c, architect finding №1): ONLY the plain sum
			// c_my + c_n is swap-invariant — `1.0f + c_my + c_n` would group
			// as (1+c_my)+c_n vs (1+c_n)+c_my across the seam and silently
			// split the pair's verdicts. The isolated c_sum intermediate IS
			// the fix; never inline it.
			const float c_my = data.lookup_tables.catalog.heat_capacity_of(my_word.index());
			const float c_n = data.lookup_tables.catalog.heat_capacity_of(n_word.index());
			const float c_sum = c_my + c_n;            // commutative — symmetric
			const float denom = 1.0f + c_sum;
			const float k_tgt = s_total / denom;
			const float dk_full = tick.beta * (k_tgt - k_n);

			// NO sign rule (production 2026-07-14, see the header): the
			// relaxation direction is phase-even; the rule was the A·β pump.
			if (dk_full == 0.0f) continue;

			// Caps (§4.3): one common shrink factor s.
			float s = 1.0f;
			const float abs_dk = fabsf(dk_full);
			if (abs_dk > ecfg::EXCHANGE_EPS_MAX) {
				s = ecfg::EXCHANGE_EPS_MAX / abs_dk;
			}
			if (dk_full > 0.0f) {
				const float k_room = 0.5f * mu
					* (ecfg::EXCHANGE_V_CAP_SQ - v_n * v_n);
				if (k_room <= 0.0f) continue;   // already at/over the cap
				if (s * dk_full > k_room) s = k_room / dk_full;
			}

			// Buffer deltas: per-buffer β·s-step toward the OWN c-weighted
			// target, truncated toward zero, clamped independently against the
			// own balance (underflow guard) and the cap room (saturation
			// guard). Each side's target uses its OWN c — the self/partner
			// swap maps the transaction onto itself exactly (both sides
			// compute both targets from identical reads).
			const float e_tgt_my = s_total * (c_my / denom);
			const float e_tgt_n = s_total * (c_n / denom);
			const float scale = s * tick.beta;
			const float d_my_f = scale
				* (e_tgt_my - static_cast<float>(my_e) * ecfg::E_INT_QUANTUM);
			const float d_n_f = scale
				* (e_tgt_n - static_cast<float>(n_e) * ecfg::E_INT_QUANTUM);
			long long d_my = static_cast<long long>(
				d_my_f * ecfg::E_INT_INV_QUANTUM);
			long long d_n = static_cast<long long>(
				d_n_f * ecfg::E_INT_INV_QUANTUM);
			const long long my_room = static_cast<long long>(0xFFFFFFFFull - my_e);
			const long long n_room = static_cast<long long>(0xFFFFFFFFull - n_e);
			if (d_my < -static_cast<long long>(my_e)) d_my = -static_cast<long long>(my_e);
			if (d_my > my_room) d_my = my_room;
			if (d_n < -static_cast<long long>(n_e)) d_n = -static_cast<long long>(n_e);
			if (d_n > n_room) d_n = n_room;
			if (d_my == 0 && d_n == 0) continue;

			// Kinetics receives EXACTLY the negated integer transfer (§3.3).
			const float dk_exact = -static_cast<float>(d_my + d_n)
				* ecfg::E_INT_QUANTUM;
			float vn2 = v_n * v_n + 2.0f * dk_exact * inv_mu;
			vn2 = fmaxf(vn2, 0.0f);
			const float v_n_new = (v_n < 0.0f) ? -sqrtf(vn2) : sqrtf(vn2);
			const float dp = mu * (v_n_new - v_n);

			// Own half only: v_self -= (Δp/m_self)·n̂(self→partner).
			const float f = dp * inv_m_my;
			lj_data.exch_dv_x[i] = -f * n_axis.x;
			lj_data.exch_dv_y[i] = -f * n_axis.y;
			lj_data.exch_e[i] = static_cast<uint32_t>(
				static_cast<long long>(my_e) + d_my);
			lj_data.exch_apply[i] = 1;
		}
	}

	// X2 — apply to OWN molecules only (the single writer per molecule).
	static __global__ void exchange_apply_kernel(
		KernelDataSet data,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = data.get_domain(domain_idx);
		if (domain == nullptr) return;
		data_set::LJWorkspace& lj_data =
			data.workspaces.workspace(domain_idx)->lj_data;

		const int limit = core::config::molecules::PER_DOMAIN_LIMIT;
		int count = static_cast<int>(domain->molecules_count);
		if (count > limit) count = limit;

		for (int i = threadIdx.x; i < count; i += blockDim.x) {
			if (lj_data.exch_apply[i] == 0) continue;
			float2 v = domain->molecules.velocity[i];
			v.x += lj_data.exch_dv_x[i];
			v.y += lj_data.exch_dv_y[i];
			domain->molecules.velocity[i] = v;
			domain->molecules.e_int[i] = lj_data.exch_e[i];
		}
	}

	// ========================================================================
	// Phase: X1 (decide) -> stream barrier -> X2 (apply). Host-gated on the
	// energy switch (nullptr tick upstream = zero launches); independent of
	// the reaction catalog — an empty catalog still exchanges (§5.2).
	// ========================================================================
	struct ExchangePass {
		static void execute(const ExchangeTickInput& in,
			KernelDataSet& data,
			int domains_count,
			cudaStream_t stream)
		{
			if (domains_count <= 0) return;
			nvtx3::scoped_range _nvtx{ "energy.exchange" };

			exchange_decide_kernel<<<domains_count, EXCHANGE_BLOCK_SIZE, 0, stream>>>(
				data, in, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());

			exchange_apply_kernel<<<domains_count, EXCHANGE_BLOCK_SIZE, 0, stream>>>(
				data, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
