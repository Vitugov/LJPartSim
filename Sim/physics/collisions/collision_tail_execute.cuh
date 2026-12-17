#pragma once

#include <cuda_runtime.h>
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/collisions/collision_format.cuh"
#include "physics/reactions/reactions_state.h"
#include "physics/reactions/reaction_hashes.cuh"
#include "physics/helpers/energy_helpers.cuh"
#include "physics/bond/bond_liq_anchor.cuh"
#include "physics/bond/bond_birth_tag.cuh"
#include "physics/bond/bond_dict_lookup.cuh"
#include "physics/bond/bond_obituary.cuh"
#include "core/configs/physics_config.h"
#include "core/configs/energy_config.h"
#include "core/domain_offset.h"
#include "gcore/cuda_error_check.h"
#include <nvtx3/nvtx3.hpp>

namespace particle_craft::physics_engine::collisions
{
	// ========================================================================
	// Collision TAIL executor (plan §6): consumes the verdict slot-array
	// AFTER the narrow loop, BEFORE the trailing prep — event physics from
	// the CURRENT (post-cycle) state; the trailing prep re-canonicalizes the
	// mutated set. The product math is the F13 executor's (P1 spin, R7 kicks,
	// P2 placement, P3 capacity), re-read from the live arrays.
	//
	// E1 ENERGY MODE (energy design §4.1): tick.energy_enabled OFF = the
	// legacy R7 path above, bit-exact, e_int never read. ON = the R7 kicks
	// are REPLACED by the ledger deposit: the event pool (reagent buffers +
	// rule ΔE + the [T+R] before/after difference over the ACTUALLY written
	// values) splits by weights 1 : c : c — the kinetic share leaves via the
	// existing momentum-exact axial kick (cap shortfall returns to buffers;
	// a 1-product capture has no axial mode and banks the whole pool), the
	// buffer shares land in the products' e_int.
	//
	// PARTNER (IM)MOBILITY (part B revision of the 2026-07-09 proof): the
	// inheritance semantics REWRITES both sides of a 2→2 event — the old
	// proof («the only body rewrites are the placer reusing its own
	// reactant») no longer covers fusion partners across a seam. POSITIONS
	// remain immobile (a mutation never moves a molecule; the compaction is
	// barrier-separated), so position reads stay live; every OTHER partner
	// attribute is read from the E2a0 snapshot (TailStash), written before
	// this pass's launch boundary — race-free by construction.
	//
	// The one mutation that DOES move foreign-readable slots — the dead-mark
	// compaction — is hoisted behind a stream barrier into its OWN kernel:
	// zero cross-domain reads there, race-free by construction.
	//   E2: event pass (marks + own-event writes; NO compaction);
	//   E3: serial swap-with-last compaction per domain.
	// (The former E1 partner-snapshot pass + its union scratch are GONE — the
	// race it guarded against existed only while the compaction lived inside
	// the event pass. Variant A — no tail compaction at all, the trailing
	// prep consumes the marks — is BURIED, record per owner 2026-07-09: a
	// consumed reactant that drifted out of bounds during the cycle would
	// ride PrepareTransfer to a neighbor as a live duplicate BEFORE the
	// post-transfer removal hook could flag it (leave_flags are reassigned by
	// the transfer's first stage; the mech precedent is safe only because the
	// head tunnel works on canonical in-bounds positions). Revisit ONLY if a
	// future feature needs mid-update removals of drifted molecules.)
	//
	// Halves (part B): the INHERITOR side (verdict flag, canon = the rule's
	// first reagent; same-type ties by the strict total order) executes a
	// 2→1 event and mutates its node; the dying side's owner consumes +
	// obituarises its reactant. A 2→2 event executes SYMMETRICALLY — each
	// owner mutates its own node. A same-domain pair is executed ONCE at
	// the smaller slot.
	//
	// P3 (part B): fusion never appends (2→1 mutates the inheritor, 2→2
	// mutates both nodes — capacity-immune); only fission still appends its
	// product B, with the whole-event cancel on a saturated domain
	// (REACTION_DROP_CAPACITY + the verdict cleared for E2b).
	// ========================================================================

	static constexpr int TAIL_EXECUTE_BLOCK_SIZE = 64;

	__device__ __forceinline__
	float tail_clamp_kick(const float dv) {
		return fminf(dv, core::config::physics::VELOCITY_LIMIT);
	}

	// E1 (energy design §4.1): quantize one NON-NEGATIVE pool share into a
	// product's buffer; an oversized deposit saturates with its cap marker
	// (§3.2 guard 1, checklist rule 8). The pool-negative clamp + marker
	// happens ONCE per event at the pool computation, not here.
	__device__ __forceinline__
	void tail_deposit_e_int(const KernelDataSet& data, data_set::Domain* domain,
		const int domain_idx, const int slot, const float share)
	{
		namespace ecfg = core::config::energy;
		bool saturated = false;
		const data_set::e_int_t q =
			energy::float_to_e_int_saturating(share, saturated);
		if (saturated) {
			data.gpu_log.push_fields(core::log::E_INT_SATURATED,
				data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
				static_cast<uint32_t>(slot),
				static_cast<uint32_t>(fminf(
					(share - ecfg::E_INT_CAP) * ecfg::E_INT_INV_QUANTUM, 4.0e9f)),
				0u);
		}
		domain->molecules.e_int[slot] = q;
		// Bonds × reactions R4 (the §7.3 revision of the lazy birth rule): a
		// reaction product is a legal HOT birth — the anchor is COMPUTED at
		// the deposit, liq := f(e_actually_written), by the SAME f as the
		// bake (bond_liq_anchor.cuh, the primitive rule) — no phantom melt
		// credit can exist, so the former BOND_BIRTH_HOT guard call is gone.
		// A zero deposit stores f(0) — exactly what the lazy rule would do.
		if (data.domain_accessor.m_bond_off != 0u) {
			const uint16_t type = domain->molecules.molecule_type_id[slot].index();
			data.domain_accessor.bond_catalog(domain_idx)->liq[slot] =
				bond::liq_from_e(
					data.lookup_tables.catalog.liq_bounds_of(type), q);
		}
	}

	// Bonds × reactions R4: stamp a fresh product tag. Since the inheritance
	// package (part B) fusion/fission INHERITORS keep their tag (identity =
	// the lattice node) — this stamp serves BORN products (fission B) and the
	// tagless-inheritor fallback (a worldgen-legacy tagless reagent has no
	// identity to inherit — mint one so the product is first-class matter).
	// No-op outside bond worlds.
	__device__ __forceinline__
	void tail_stamp_product_tag(const KernelDataSet& data, const int domain_idx,
		const int slot, const float2 pos, const int2 grid,
		const int ordinal, const uint32_t salt)
	{
		if (data.domain_accessor.m_bond_off == 0u) return;
		data.domain_accessor.bond_catalog(domain_idx)->bond_tag[slot] =
			bond::product_birth_tag(bond::float_bits(pos.x), bond::float_bits(pos.y),
				grid, ordinal, salt);
	}

	// Part B: mutate a molecule IN PLACE into a product — the inheritance
	// write. Deliberately narrower than tail_write_product: POSITION, the
	// bond planes (tag/rows/liq — liq is re-anchored by the deposit) and
	// tracked_id are KEPT (identity = the lattice node; a tracked molecule
	// stays tracked through its chemistry).
	__device__ __forceinline__
	void tail_mutate_product(data_set::Domain* domain, int slot, uint8_t type,
		float2 vel, float orientation, float ang_vel)
	{
		domain->molecules.velocity[slot] = vel;
		domain->molecules.orientation[slot] = data_set::orient_t(orientation);
		domain->molecules.angular_velocity[slot] = data_set::ang_vel_t(ang_vel);
		domain->molecules.molecule_type_id[slot] = data_set::MolType::from_index(type);
		data_set::lambda_t intro;
		intro.start_counter();                       // R9: products soft-intro
		domain->molecules.lambda[slot] = intro;
		domain->molecules.acceleration_x[slot] = 0;
		domain->molecules.acceleration_y[slot] = 0;
		domain->molecules.angular_acceleration[slot] = 0;
		domain->molecules.e_int[slot] = 0;
	}

	// Part B: keep-or-mint the inheritor's tag (bond worlds). A nonzero tag
	// IS the inherited identity — every partner half-record referencing it
	// stays valid with zero row edits. A tagless inheritor mints fresh.
	__device__ __forceinline__
	void tail_inherit_tag(const KernelDataSet& data, const int domain_idx,
		const int slot, const float2 pos, const int2 grid,
		int& birth_ordinal, const uint32_t salt)
	{
		if (data.domain_accessor.m_bond_off == 0u) return;
		if (data.domain_accessor.bond_catalog(domain_idx)->bond_tag[slot] != 0u) return;
		tail_stamp_product_tag(data, domain_idx, slot, pos, grid,
			birth_ordinal++, salt);
	}

	// Part B: the fate of a slot as told by ITS verdict (valid post-E2a1:
	// capacity-cancelled fissions and appended-slot leftovers clear theirs).
	enum TailFate : int { TAIL_FATE_NONE = 0, TAIL_FATE_MUTATED = 1, TAIL_FATE_DIED = 2 };

	__device__ __forceinline__
	TailFate tail_verdict_fate(const uint32_t v,
		const reactions::ReactionRuleGpu* rules)
	{
		if (v == VERDICT_NONE) return TAIL_FATE_NONE;
		if (verdict_kind(v) == VERDICT_KIND_FUSION) {
			if (rules[verdict_rule(v)].product_count == 2) return TAIL_FATE_MUTATED;
			return verdict_inherits(v) ? TAIL_FATE_MUTATED : TAIL_FATE_DIED;
		}
		return TAIL_FATE_MUTATED;   // fission: the parent inherits
	}

	// E1: the event pool clamp (design §4.1 fmax + open-question-5 default:
	// a legalized leak in a rare endothermic corner, logged per event).
	__device__ __forceinline__
	float tail_clamp_pool(const KernelDataSet& data, const int domain_idx,
		const int slot, const float pool)
	{
		namespace ecfg = core::config::energy;
		if (pool >= 0.0f) return pool;
		data.gpu_log.push_fields(core::log::E_INT_POOL_NEGATIVE,
			data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
			static_cast<uint32_t>(slot),
			static_cast<uint32_t>(fminf(-pool * ecfg::E_INT_INV_QUANTUM, 4.0e9f)),
			0u);
		return 0.0f;
	}

	// Write one product molecule into slot `slot` of the own domain — every
	// persistent field initialized (checklist rule 7: a stale slot is silent
	// corruption).
	__device__ __forceinline__
	void tail_write_product(data_set::Domain* domain, int slot, uint8_t type,
		float2 pos, float2 vel, float orientation, float ang_vel)
	{
		domain->molecules.position[slot] = pos;
		domain->molecules.velocity[slot] = vel;
		domain->molecules.orientation[slot] = data_set::orient_t(orientation);
		domain->molecules.angular_velocity[slot] = data_set::ang_vel_t(ang_vel);
		domain->molecules.molecule_type_id[slot] = data_set::MolType::from_index(type);
		data_set::lambda_t intro;
		intro.start_counter();                       // R9: products soft-intro
		domain->molecules.lambda[slot] = intro;
		domain->molecules.acceleration_x[slot] = 0;
		domain->molecules.acceleration_y[slot] = 0;
		domain->molecules.angular_acceleration[slot] = 0;
		domain->molecules.tracked_id[slot] = 0;
		domain->molecules.e_int[slot] = 0;
	}

	// E2a0 — the OLD-STATE snapshot pass (part B находка-1): the symmetric
	// 2→2 execution mutates BOTH sides of a seam in E2a1, and the E2b bond
	// bookings need pre-event types/liqs — a live read of a foreign
	// participant would be torn. Every verdict-carrying molecule's old
	// attributes go into the TailStash (the BasePairList alias — dead from
	// the end of the narrow loop); the later passes read them race-free
	// (kernel-launch boundaries are the barriers). Early exit: the K2 event
	// flag (owner directive — 99% of updates pay one read).
	static __global__ void collision_tail_snapshot_kernel(
		KernelDataSet data,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = data.get_domain(domain_idx);
		if (domain == nullptr) return;
		data_set::LJWorkspace& lj_data =
			data.workspaces.workspace(domain_idx)->lj_data;
		if (lj_data.collision_has_events == 0) return;
		data_set::TailStash* stash = lj_data.tail_stash();
		const data_set::BondCatalog* catalog =
			(data.domain_accessor.m_bond_off != 0u)
			? data.domain_accessor.bond_catalog(domain_idx) : nullptr;

		const int limit = core::config::molecules::PER_DOMAIN_LIMIT;
		int count = static_cast<int>(domain->molecules_count);
		if (count > limit) count = limit;
		for (int i = threadIdx.x; i < count; i += blockDim.x) {
			if (lj_data.collision_verdict[i] == VERDICT_NONE) continue;
			stash->vel[i] = domain->molecules.velocity[i];
			stash->omega[i] = domain->molecules.angular_velocity[i].to_float();
			stash->e_int[i] = domain->molecules.e_int[i];
			stash->type[i] = domain->molecules.molecule_type_id[i].index();
			stash->liq[i] = (catalog != nullptr) ? catalog->liq[i] : 0;
		}
	}

	// E2a1 — the serial event pass (one block per domain: a parallel dead-mark
	// wipe, then THREAD 0 in ascending slot order — events are rare, and the
	// serial pass is what makes slot assignment and capacity checks
	// DETERMINISTIC, F13-R9 carried over). Inheritance semantics (part B):
	// fusion/fission INHERITORS are MUTATED in place (slot, tag, bonds,
	// position, tracked_id kept); 2→2 executes SYMMETRICALLY (each owner
	// mutates its own node — no appends, capacity-immune); the 2→1 dying
	// side is dead-marked by its owner, which also publishes its obituary
	// (the S3 death channel — partners' halves drop at the next prune).
	// Fission still appends product B; molecules_count is republished WITH
	// the appends — the compaction kernel picks it up after the barrier.
	static __global__ void collision_tail_execute_kernel(
		KernelDataSet data,
		reactions::ReactionsTickInput tick,
		igw::DomainOffsets** offsets,
		const int domains_count)
	{
		namespace rcfg = core::config::reactions;
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = data.get_domain(domain_idx);
		if (domain == nullptr) return;
		data_set::LJWorkspace& lj_data =
			data.workspaces.workspace(domain_idx)->lj_data;
		if (lj_data.collision_has_events == 0) return;   // early exit (99%)
		const igw::DomainNeighbors& neighbors = data.domains_neighbors[domain_idx];

		for (int i = threadIdx.x; i < core::config::molecules::PER_DOMAIN_LIMIT;
			i += blockDim.x) {
			lj_data.collision_dead[i] = 0;
		}
		__syncthreads();
		if (threadIdx.x != 0) return;

		const int2 my_grid = offsets[domain_idx]->domain_offset;
		const int limit = core::config::molecules::PER_DOMAIN_LIMIT;
		int count = static_cast<int>(domain->molecules_count);
		if (count > limit) count = limit;
		const int count0 = count;   // verdicts exist only for the pre-tail set

		// Event counters (plan step 3): committed tallied where the event is
		// EXECUTED once globally — the placer for fusion (the consumer half
		// counts nothing), the owner for fission; dropped = capacity losses.
		uint32_t committed = 0;
		uint32_t dropped = 0;
		// R4: the product-tag ordinal (thread-0 ascending-slot write order =
		// deterministic) + the update salt. Counted per WRITTEN product.
		int birth_ordinal = 0;
		const uint32_t tag_salt = tick.world_seed ^ tick.update_index;

		// ---- Pass 1: fusion events (inheritance semantics, part B) ----
		for (int w = 0; w < count0; ++w) {
			const uint32_t v = lj_data.collision_verdict[w];
			if (verdict_kind(v) != VERDICT_KIND_FUSION) continue;
			const data_set::mol_ref pref =
				data_set::mol_ref::from_raw(verdict_ref16(v));
			const uint8_t dir = pref.get_domain_dir();
			const uint16_t j = pref.get_mol_idx();
			const bool local_pair = (dir == igw::directions::SELF);
			// Same-domain pair: mirrored verdicts on both slots — process
			// once at the SMALLER slot (the j<=w guard of the staged scheme).
			if (local_pair && static_cast<int>(j) < w) continue;
			const bool i_inherit = verdict_inherits(v);

			const data_set::Domain* nd = domain;
			int n_idx = domain_idx;
			if (!local_pair) {
				if (!neighbors.has_neighbor[dir]) continue;   // structurally impossible
				n_idx = neighbors.neighbor_indices[dir];
				nd = data.get_domain(n_idx);
				if (nd == nullptr) continue;
			}
			const reactions::ReactionRuleGpu rule = tick.rules[verdict_rule(v)];

			// The 2→1 CONSUMER half (cross-seam, my side dies): dead-mark +
			// obituary (the S3 channel — the partners' halves drop at the
			// next prune), and the inheritor's owner executes the event.
			if (rule.product_count == 1 && !local_pair && !i_inherit) {
				bond::publish_obituaries(data.workspaces, data.domain_accessor,
					domain_idx, w, data.gpu_log);
				lj_data.collision_dead[w] = 1;
				continue;
			}

			// OLD attributes come from the E2a0 stashes — NOT live reads:
			// the symmetric 2→2 execution mutates BOTH sides of a seam in
			// this very pass (the part-A immobility proof no longer covers
			// fusion partners). POSITIONS stay live — a mutation never moves
			// a molecule, and the compaction is barrier-separated.
			const data_set::TailStash* my_stash = lj_data.tail_stash();
			const data_set::TailStash* n_stash = local_pair ? my_stash
				: data.workspaces.workspace(n_idx)->lj_data.tail_stash();
			const float2 rb_local = nd->molecules.position[j];
			const float2 vb = n_stash->vel[j];
			const float wb = n_stash->omega[j];
			const uint16_t type_b = n_stash->type[j];

			const float2 ra = domain->molecules.position[w];
			const float2 va = my_stash->vel[w];
			const float wa = my_stash->omega[w];
			const uint16_t type_a = my_stash->type[w];
			const float2 rb = core::operations::offset::offset_position(rb_local, dir);

			const float m_a = tick.mass_table[type_a];
			const float m_b = tick.mass_table[type_b];
			const float inv_mab = 1.0f / (m_a + m_b);
			const float2 com = make_float2(
				(m_a * ra.x + m_b * rb.x) * inv_mab,
				(m_a * ra.y + m_b * rb.y) * inv_mab);

			// E1 gate ON: the reagents' buffers enter the event pool (§4.1).
			// Gate OFF: the column is never read (§6).
			const float e_reagents = tick.energy_enabled
				? energy::e_int_to_float(my_stash->e_int[w])
				  + energy::e_int_to_float(n_stash->e_int[j])
				: 0.0f;

			// ---- pair state (momentum exact, P1 spin) — the staged
			// executor's math over the STASHED old attributes ----
			const float2 momentum = make_float2(
				m_a * va.x + m_b * vb.x, m_a * va.y + m_b * vb.y);
			const float2 v_pair = make_float2(
				momentum.x * inv_mab, momentum.y * inv_mab);
			float l_pair =
				m_a * ((ra.x - com.x) * (va.y - v_pair.y) - (ra.y - com.y) * (va.x - v_pair.x))
				+ m_b * ((rb.x - com.x) * (vb.y - v_pair.y) - (rb.y - com.y) * (vb.x - v_pair.x));
			l_pair += tick.moi_table[type_a] * wa + tick.moi_table[type_b] * wb;

			// Deterministic event hash inputs: stable identities of the
			// PRE-EVENT owner-local states (the same bits K2 hashed).
			const int2 grid_b = local_pair ? my_grid : make_int2(
				my_grid.x + igw::directions::vec_from_idx(dir).x,
				my_grid.y + igw::directions::vec_from_idx(dir).y);
			const uint32_t id_a = reactions::stable_identity(my_grid, ra, type_a);
			const uint32_t id_b = reactions::stable_identity(grid_b, rb_local, type_b);

			if (rule.product_count == 1) {
				// 2→1: the INHERITOR mutates in place (slot, tag, bonds,
				// position, tracked kept — identity = the lattice node); the
				// dying side is consumed + obituarised. Zero appends.
				const int inherit_slot = i_inherit ? w : static_cast<int>(j);
				if (local_pair) {
					const int dying_slot = i_inherit ? static_cast<int>(j) : w;
					bond::publish_obituaries(data.workspaces, data.domain_accessor,
						domain_idx, dying_slot, data.gpu_log);
					lj_data.collision_dead[dying_slot] = 1;
				}
				// Orientation axis A->B (deterministic; hash direction when
				// degenerate) — also the legacy kick direction seed.
				float ax = rb.x - ra.x;
				float ay = rb.y - ra.y;
				const float alen = sqrtf(ax * ax + ay * ay);
				if (alen > 1e-6f) { ax /= alen; ay /= alen; }
				else {
					const float theta = 6.2831853f * reactions::hash_to_unit_float(
						reactions::hash_combine(
							tick.world_seed ^ tick.update_index, id_a ^ id_b));
					ax = cosf(theta); ay = sinf(theta);
				}
				const float orientation_c = atan2f(ay, ax);

				const uint8_t type_c = rule.product_a;
				const float m_c = tick.mass_table[type_c];
				float2 v_c = make_float2(momentum.x / m_c, momentum.y / m_c);
				// R7 (gate OFF, legacy): exothermic ΔE = immediate kick,
				// deterministic-hash direction, velocity-capped. Gate ON: no
				// kick — the whole pool banks below (E1).
				if (!tick.energy_enabled && rule.delta_e > 0.0f) {
					const float dv = tail_clamp_kick(sqrtf(2.0f * rule.delta_e / m_c));
					const float theta = 6.2831853f * reactions::hash_to_unit_float(
						reactions::hash_combine(reactions::hash_combine(
							tick.world_seed ^ tick.update_index, id_a ^ id_b),
							0xC1CADAu));
					v_c.x += dv * cosf(theta);
					v_c.y += dv * sinf(theta);
				}
				const float moi_c = tick.moi_table[type_c];
				float omega_c = 0.0f;
				if (moi_c > 0.0f) {
					omega_c = l_pair / moi_c;
					const float lim = core::config::molecules::ANGULAR_VELOCITY_LIMIT;
					omega_c = fminf(fabsf(omega_c), lim) * copysignf(1.0f, omega_c);
				}
				tail_mutate_product(domain, inherit_slot, type_c, v_c,
					orientation_c, omega_c);
				tail_inherit_tag(data, domain_idx, inherit_slot,
					domain->molecules.position[inherit_slot], my_grid,
					birth_ordinal, tag_salt);
				++committed;
				if (tick.energy_enabled) {
					// §4.1, 1-product capture: no axial mode exists — the
					// WHOLE pool banks into the product regardless of c
					// (third-body physics). "After" is computed from the
					// ACTUALLY written v_c/ω_c, so the ω-cap loss is booked.
					const float t_before = 0.5f * (m_a * (va.x * va.x + va.y * va.y)
						+ m_b * (vb.x * vb.x + vb.y * vb.y));
					const float r_before = 0.5f * (tick.moi_table[type_a] * wa * wa
						+ tick.moi_table[type_b] * wb * wb);
					const float t_after = 0.5f * m_c * (v_c.x * v_c.x + v_c.y * v_c.y);
					const float r_after = 0.5f * moi_c * omega_c * omega_c;
					const float pool = tail_clamp_pool(data, domain_idx, inherit_slot,
						e_reagents + rule.delta_e
						+ (t_before + r_before) - (t_after + r_after));
					tail_deposit_e_int(data, domain, domain_idx, inherit_slot, pool);
				}
			} else {
				// 2→2 SYMMETRIC execution (part B): each owner mutates ITS
				// node — the inheritor side into product_a, the other into
				// product_b. Nobody dies, nothing appends (capacity-immune).
				// Both sides compute the identical pool/kick from the
				// stashes: two-term sums are commutative, divisions run the
				// same instruction on the same bits, and the kick axis lives
				// in the INHERITOR's home frame (grid deltas are exact float
				// integers) — bit-agreed across the seam by construction.
				const uint8_t type_c = rule.product_a;
				const uint8_t type_d = rule.product_b;
				const float m_c = tick.mass_table[type_c];
				const float m_d = tick.mass_table[type_d];
				// Node-local old state, keyed by ROLE.
				const float2 v_inh_old = i_inherit ? va : vb;
				const float2 v_non_old = i_inherit ? vb : va;
				const float w_inh_old = i_inherit ? wa : wb;
				const float w_non_old = i_inherit ? wb : wa;
				const float m_inh_old = i_inherit ? m_a : m_b;
				const float m_non_old = i_inherit ? m_b : m_a;
				const uint16_t t_inh_old = i_inherit ? type_a : type_b;
				const uint16_t t_non_old = i_inherit ? type_b : type_a;
				// Per-node momentum conservation (part B decision 3): each
				// node keeps ITS momentum — the total is exact by summation.
				const float2 v_c0 = make_float2(
					v_inh_old.x * m_inh_old / m_c, v_inh_old.y * m_inh_old / m_c);
				const float2 v_d0 = make_float2(
					v_non_old.x * m_non_old / m_d, v_non_old.y * m_non_old / m_d);
				const float moi_c = tick.moi_table[type_c];
				const float moi_d = tick.moi_table[type_d];
				// Per-node angular momentum; the moi change books via r_after.
				const float om_c = (moi_c > 0.0f)
					? w_inh_old * tick.moi_table[t_inh_old] / moi_c : 0.0f;
				const float om_d = (moi_d > 0.0f)
					? w_non_old * tick.moi_table[t_non_old] / moi_d : 0.0f;
				// The kick axis u: inheritor -> non-inheritor, in the
				// inheritor's home frame.
				const int2 inh_grid = i_inherit ? my_grid : grid_b;
				const int2 non_grid = i_inherit ? grid_b : my_grid;
				const float2 inh_local = i_inherit ? ra : rb_local;
				const float2 non_local = i_inherit ? rb_local : ra;
				float ux = (non_local.x + static_cast<float>(non_grid.x - inh_grid.x)
					* core::config::domains::WIDTH_F) - inh_local.x;
				float uy = (non_local.y + static_cast<float>(non_grid.y - inh_grid.y)
					* core::config::domains::HEIGHT_F) - inh_local.y;
				const float ulen = sqrtf(ux * ux + uy * uy);
				if (ulen > 1e-6f) { ux /= ulen; uy /= ulen; }
				else {
					const float theta = 6.2831853f * reactions::hash_to_unit_float(
						reactions::hash_combine(
							tick.world_seed ^ tick.update_index, id_a ^ id_b));
					ux = cosf(theta); uy = sinf(theta);
				}
				float s_c = 0.0f, s_d = 0.0f;
				float dep_c = 0.0f, dep_d = 0.0f;   // E1: per-product buffer shares
				if (!tick.energy_enabled) {
					// R7 (gate OFF, legacy): axial ΔE kick.
					if (rule.delta_e > 0.0f) {
						s_c = tail_clamp_kick(sqrtf(2.0f * rule.delta_e * m_d / (m_c * (m_c + m_d))));
						s_d = s_c * m_c / m_d;
					}
				} else {
					// E1 (§4.1): pool from the s=0 baseline; buffer shares
					// ∝ c_C:c_D (IEEE division — the fast-math trap; see the
					// react_energy golden history). Per-node baselines are
					// NOT equal (v_C0 ≠ v_D0 — part B), so the kick's cross
					// terms do NOT cancel: the banked remainder is measured
					// against the ACTUAL kinetic delta of the written
					// velocities, keeping the ledger exact by construction
					// (the s8b full-ledger gate).
					const float t_before = 0.5f * (m_a * (va.x * va.x + va.y * va.y)
						+ m_b * (vb.x * vb.x + vb.y * vb.y));
					const float r_before = 0.5f * (tick.moi_table[type_a] * wa * wa
						+ tick.moi_table[type_b] * wb * wb);
					const float t_after0 = 0.5f * (m_c * (v_c0.x * v_c0.x + v_c0.y * v_c0.y)
						+ m_d * (v_d0.x * v_d0.x + v_d0.y * v_d0.y));
					const float r_after = 0.5f * (moi_c * om_c * om_c
						+ moi_d * om_d * om_d);
					const float pool = tail_clamp_pool(data, domain_idx, w,
						e_reagents + rule.delta_e
						+ (t_before + r_before) - (t_after0 + r_after));
					const float c_prod_c = data.lookup_tables.catalog.heat_capacity_of(type_c);
					const float c_prod_d = data.lookup_tables.catalog.heat_capacity_of(type_d);
					const float c_sum = c_prod_c + c_prod_d;
					const float k_target = pool / (1.0f + c_sum);
					if (k_target > 0.0f) {
						s_c = tail_clamp_kick(sqrtf(2.0f * k_target * m_d / (m_c * (m_c + m_d))));
						s_d = s_c * m_c / m_d;
					}
					const float2 v_c_fin = make_float2(v_c0.x - s_c * ux, v_c0.y - s_c * uy);
					const float2 v_d_fin = make_float2(v_d0.x + s_d * ux, v_d0.y + s_d * uy);
					const float t_after = 0.5f * (m_c * (v_c_fin.x * v_c_fin.x + v_c_fin.y * v_c_fin.y)
						+ m_d * (v_d_fin.x * v_d_fin.x + v_d_fin.y * v_d_fin.y));
					const float k_actual = t_after - t_after0;
					const float rem = fmaxf(0.0f, pool - k_actual);
					dep_c = rem * __fdiv_rn(c_prod_c, c_sum);
					dep_d = rem * __fdiv_rn(c_prod_d, c_sum);
				}
				// Apply to MY node(s); a local pair does both here. The
				// separating kick: inheritor away from the partner (−u).
				const int slot_inh = i_inherit ? w : static_cast<int>(j);
				const int slot_non = i_inherit ? static_cast<int>(j) : w;
				const float orient_u = atan2f(uy, ux);
				if (local_pair || i_inherit) {
					tail_mutate_product(domain, slot_inh, type_c,
						make_float2(v_c0.x - s_c * ux, v_c0.y - s_c * uy),
						orient_u, om_c);
					tail_inherit_tag(data, domain_idx, slot_inh,
						domain->molecules.position[slot_inh], my_grid,
						birth_ordinal, tag_salt);
					if (tick.energy_enabled) {
						tail_deposit_e_int(data, domain, domain_idx, slot_inh, dep_c);
					}
				}
				if (local_pair || !i_inherit) {
					tail_mutate_product(domain, slot_non, type_d,
						make_float2(v_d0.x + s_d * ux, v_d0.y + s_d * uy),
						orient_u, om_d);
					tail_inherit_tag(data, domain_idx, slot_non,
						domain->molecules.position[slot_non], my_grid,
						birth_ordinal, tag_salt);
					if (tick.energy_enabled) {
						tail_deposit_e_int(data, domain, domain_idx, slot_non, dep_d);
					}
				}
				if (local_pair || i_inherit) ++committed;
			}
		}

		// ---- Pass 2: fission events (fully local; fusion-first was applied
		// at the decision, so a fissioning molecule was never consumed) ----
		for (int w = 0; w < count0; ++w) {
			const uint32_t v = lj_data.collision_verdict[w];
			const uint32_t vkind = verdict_kind(v);
			if (vkind != VERDICT_KIND_FISSION
				&& vkind != VERDICT_KIND_FISSION_THERMAL) continue;
			if (lj_data.collision_dead[w]) continue;     // defensive (cannot happen)
			const reactions::ReactionRuleGpu rule = tick.rules[verdict_rule(v)];

			// P3: A mutates the parent in place, B appends -> ONE reservation;
			// a failed reservation cancels the WHOLE event (local, as today).
			// The verdict is CLEARED on cancel so E2b never mistakes the
			// untouched parent for a mutant.
			if (count + 1 > limit) {
				++dropped;
				data.gpu_log.push_fields(core::log::REACTION_DROP_CAPACITY,
					data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
					static_cast<uint32_t>(w), 1u,
					static_cast<uint32_t>(limit));
				lj_data.collision_verdict[w] = VERDICT_NONE;
				continue;
			}
			++committed;

			const float2 pos_c = domain->molecules.position[w];
			const float2 vel_c = domain->molecules.velocity[w];
			const float omega_c = domain->molecules.angular_velocity[w].to_float();
			const uint16_t type_parent = domain->molecules.molecule_type_id[w].index();
			// E1 gate ON: the parent's buffer enters the pool (§4.1 fission:
			// E_C only — read BEFORE product A overwrites slot w below).
			const float e_parent = tick.energy_enabled
				? energy::e_int_to_float(domain->molecules.e_int[w]) : 0.0f;
			// C's orientation axis (P2: deterministic placement axis).
			const float2 cs = domain->molecules.orientation[w].cos_sin();
			const float ax = cs.x, ay = cs.y;

			const uint8_t type_a = rule.product_a;
			const uint8_t type_b = rule.product_b;
			const float m_a = tick.mass_table[type_a];
			const float m_b = tick.mass_table[type_b];
			const float m_c = tick.mass_table[type_parent];
			const float inv_mab = 1.0f / (m_a + m_b);
			// Momentum-exact base velocity with the ACTUAL declared masses
			// (R4: no balance validation): m_C·v_C = (m_A + m_B)·v_base.
			const float2 v_base = make_float2(
				vel_c.x * m_c * inv_mab, vel_c.y * m_c * inv_mab);
			// Part B: product A INHERITS the parent — it stays exactly at the
			// parent's position (the lattice node does not move); product B
			// is BORN at the full pair separation along the parent's axis.
			// The mass-weighted COM split and the ω×r orbital carry died with
			// the node placement: the COM shifts by m_B·SEP/(m_A+m_B) and the
			// products' spin leaves as booked r_after loss — both accepted
			// (part B шаг-0 (г); linear momentum stays EXACT: the kicks
			// cancel by construction and v_base is mass-exact).
			const float sep_b = 2.0f * rcfg::FISSION_PLACEMENT_OFFSET;
			float s_a = 0.0f, s_b = 0.0f;
			float dep_a = 0.0f, dep_b = 0.0f;   // E1: per-product buffer shares
			if (!tick.energy_enabled) {
				// R7 (gate OFF, legacy): axial ΔE kick.
				if (rule.delta_e > 0.0f) {
					s_a = tail_clamp_kick(sqrtf(2.0f * rule.delta_e * m_b / (m_a * (m_a + m_b))));
					s_b = s_a * m_a / m_b;
				}
			} else {
				// E1 (§4.1 fission): pool = E_C + ΔE + the ledger correction
				// over the s=0 baseline (v_A0 == v_B0 == v_base — the kick is
				// orthogonal-clean and K_actual exact), split by the
				// products' per-molecule c. E4: a THERMAL event pays E_diss
				// out of the parent's buffer (sufficiency-guarded at K2).
				const float e_cost = (vkind == VERDICT_KIND_FISSION_THERMAL)
					? rule.dissociation_energy : 0.0f;
				const float moi_parent = tick.moi_table[type_parent];
				const float moi_a = tick.moi_table[type_a];
				const float moi_b = tick.moi_table[type_b];
				const float t_before = 0.5f * m_c
					* (vel_c.x * vel_c.x + vel_c.y * vel_c.y);
				const float r_before = 0.5f * moi_parent * omega_c * omega_c;
				const float om_a = (moi_a > 0.0f) ? omega_c : 0.0f;
				const float om_b = (moi_b > 0.0f) ? omega_c : 0.0f;
				const float t_after0 = 0.5f * (m_a + m_b)
					* (v_base.x * v_base.x + v_base.y * v_base.y);
				const float r_after = 0.5f * (moi_a * om_a * om_a
					+ moi_b * om_b * om_b);
				const float pool = tail_clamp_pool(data, domain_idx, w,
					(e_parent - e_cost) + rule.delta_e
					+ (t_before + r_before) - (t_after0 + r_after));
				const float c_prod_a = data.lookup_tables.catalog.heat_capacity_of(type_a);
				const float c_prod_b = data.lookup_tables.catalog.heat_capacity_of(type_b);
				const float c_sum = c_prod_a + c_prod_b;
				const float k_target = pool / (1.0f + c_sum);
				if (k_target > 0.0f) {
					s_a = tail_clamp_kick(sqrtf(2.0f * k_target * m_b / (m_a * (m_a + m_b))));
					s_b = s_a * m_a / m_b;
				}
				const float k_actual = 0.5f * (m_a * s_a * s_a + m_b * s_b * s_b);
				const float rem = fmaxf(0.0f, pool - k_actual);
				// IEEE division REQUIRED — see the fusion site's comment (the
				// fast-math trap: exact 0.5f under uniform c needs __fdiv_rn).
				dep_a = rem * __fdiv_rn(c_prod_a, c_sum);
				dep_b = rem * __fdiv_rn(c_prod_b, c_sum);
			}
			const float2 v_a = make_float2(
				v_base.x + s_a * ax, v_base.y + s_a * ay);
			const float2 v_b = make_float2(
				v_base.x - s_b * ax, v_base.y - s_b * ay);
			const float orient_f = atan2f(ay, ax);

			// A: the mutation (slot, tag, bonds, position, tracked kept).
			tail_mutate_product(domain, w, type_a, v_a, orient_f,
				(tick.moi_table[type_a] > 0.0f) ? omega_c : 0.0f);
			tail_inherit_tag(data, domain_idx, w, pos_c, my_grid,
				birth_ordinal, tag_salt);
			// B: born fresh at the full separation; its (stale) verdict slot
			// is cleared so E2b never misreads an appended slot.
			const int slot_b = count++;
			const float2 pos_prod_b = make_float2(
				pos_c.x - sep_b * ax, pos_c.y - sep_b * ay);
			tail_write_product(domain, slot_b, type_b, pos_prod_b,
				v_b, orient_f,
				(tick.moi_table[type_b] > 0.0f) ? omega_c : 0.0f);
			tail_stamp_product_tag(data, domain_idx, slot_b, pos_prod_b,
				my_grid, birth_ordinal++, tag_salt);
			lj_data.collision_verdict[slot_b] = VERDICT_NONE;
			if (tick.energy_enabled) {
				tail_deposit_e_int(data, domain, domain_idx, w, dep_a);
				tail_deposit_e_int(data, domain, domain_idx, slot_b, dep_b);
			}
		}

		// Republish the count WITH the appends; the dead bodies are still in
		// place — the compaction kernel removes them after the barrier.
		domain->molecules_count = static_cast<uint32_t>(count);

		// Cumulative event counters — int atomicAdd, order-free sums.
		if (tick.event_counters != nullptr && (committed | dropped) != 0u) {
			if (committed) atomicAdd(&tick.event_counters[0], committed);
			if (dropped) atomicAdd(&tick.event_counters[1], dropped);
		}
	}

	// E2b — the BOND LEDGER pass (part B находка-1), its own launch between
	// the event pass and the compaction: every read it makes of a foreign
	// molecule (type/liq/verdict/stash) is FINAL after the E2a1 boundary, and
	// the compaction that moves slots is still ahead — race-free and
	// deterministic by construction. Serial thread-0 per domain, single
	// writer (its OWN molecules' e_int only). Books:
	//   (1) the 2→1 dying side's RUPTURE DEBT — the full pair value
	//       2·δ = (1−liq_pair)(U_wall − U_bond) per live bond at the OLD
	//       state (partner olds from the stashes) — debited to the INHERITOR
	//       (the event's bank; the K2 gate pre-checked the same sum on
	//       pre-loop positions);
	//   (2) each mutant's RE-PARAMETERIZATION over its surviving bonds —
	//       Δ = δ(new params, anchor liq) − δ(old params, old liq), full
	//       pair if the partner is untouched, HALF if the partner mutated
	//       too (it books its own half), skipped if the partner died (its
	//       event paid the full removal).
	// Early exits: not a bond world; no events (the K2 flag).
	static __global__ void collision_tail_book_kernel(
		KernelDataSet data,
		reactions::ReactionsTickInput tick,
		igw::DomainOffsets** offsets,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		if (data.domain_accessor.m_bond_off == 0u) return;
		data_set::Domain* domain = data.get_domain(domain_idx);
		if (domain == nullptr) return;
		data_set::LJWorkspace& lj_data =
			data.workspaces.workspace(domain_idx)->lj_data;
		if (lj_data.collision_has_events == 0) return;
		if (threadIdx.x != 0) return;

		namespace ecfg = core::config::energy;
		const igw::DomainNeighbors& neighbors = data.domains_neighbors[domain_idx];
		int2 grids[igw::directions::COUNT];
		const int2 my_grid = offsets[domain_idx]->domain_offset;
		for (int d = 0; d < igw::directions::COUNT; ++d) {
			const char2 dv = igw::directions::vec_from_idx(static_cast<uint8_t>(d));
			grids[d] = make_int2(my_grid.x + dv.x, my_grid.y + dv.y);
		}
		const bond::DictViewer viewer{
			&data.workspaces.bond(domain_idx)->dict,
			lj_data.win_molecular.mol_refs, &neighbors, grids };
		const data_set::TailStash* my_stash = lj_data.tail_stash();
		data_set::BondCatalog* catalog = data.domain_accessor.bond_catalog(domain_idx);
		const data_set::CatalogTables& cat = data.lookup_tables.catalog;

		// Old/new attribute resolution for ONE molecule referenced in my 3×3
		// view: fate from its verdict; olds from its stash iff it mutated.
		struct EndState {
			uint16_t type_old, type_new;
			data_set::liq_t liq_old, liq_new;
			TailFate fate;
		};
		const auto resolve_end = [&](const int src_idx, const int slot) -> EndState {
			data_set::LJWorkspace& ws =
				data.workspaces.workspace(src_idx)->lj_data;
			const data_set::Domain* dom = data.get_domain(src_idx);
			const data_set::BondCatalog* cat =
				data.domain_accessor.bond_catalog(src_idx);
			EndState e;
			e.fate = tail_verdict_fate(ws.collision_verdict[slot], tick.rules);
			e.type_new = dom->molecules.molecule_type_id[slot].index();
			e.liq_new = cat->liq[slot];
			if (e.fate == TAIL_FATE_MUTATED) {
				const data_set::TailStash* st = ws.tail_stash();
				e.type_old = st->type[slot];
				e.liq_old = static_cast<data_set::liq_t>(st->liq[slot]);
			} else {
				e.type_old = e.type_new;
				e.liq_old = e.liq_new;
			}
			return e;
		};
		// δ at one end-state pair (positions are live post-loop; the SUBJECT's
		// home frame for the r arithmetic).
		const auto pair_delta = [&](const float r, const int t1, const uint8_t ord1,
			const int t2, const uint8_t ord2,
			const data_set::liq_t l1, const data_set::liq_t l2) -> float {
			const int site1 = cat.site_lj_type_of(t1, ord1);
			const int site2 = cat.site_lj_type_of(t2, ord2);
			const bond::BondPairScalars pair = bond::combine_bond_pair(
				cat.bond_scalars_of(site1), cat.bond_scalars_of(site2),
				cat.potential_of(site1).get_sigma_half(),
				cat.potential_of(site2).get_sigma_half());
			return bond::bond_event_delta_per_side(r, pair, bond::bond_liq_pair(l1, l2));
		};
		// Walk one subject's live bonds; mode selects the booking:
		//   DEBT: Σ 2·δ_old (the subject dies — full pair value per bond);
		//   REPARAM: Σ share·(δ_new − δ_old) over SURVIVING partners.
		enum WalkMode { WALK_DEBT, WALK_REPARAM };
		const auto walk_bonds = [&](const uint8_t subj_dir, const int subj_slot,
			const WalkMode mode) -> float {
			const int subj_idx = neighbors.neighbor_indices[subj_dir];
			const data_set::Domain* subj_dom = data.get_domain(subj_idx);
			if (subj_dom == nullptr) return 0.0f;
			const data_set::BondCatalog* subj_cat =
				data.domain_accessor.bond_catalog(subj_idx);
			const data_set::Chunk span = subj_cat->mol_to_sites[subj_slot];
			if (span.length == 0) return 0.0f;
			const EndState se = resolve_end(subj_idx, subj_slot);
			const int2 s_grid = grids[subj_dir];
			const float2 s_pos = subj_dom->molecules.position[subj_slot];
			float sum = 0.0f;
			for (int k = 0; k < span.length; ++k) {
				const int row = span.start + k;
				const int cnt = min(static_cast<int>(subj_cat->partner_count[row]),
					data_set::BondCatalog::ROW_SLOTS);
				for (int s = 0; s < cnt; ++s) {
					const uint32_t p_tag = subj_cat->partner_tag[row][s];
					if (p_tag == 0u) continue;
					const uint8_t p_ord = subj_cat->partner_ord[row][s];
					const bond::DictHit h = bond::bond_dict_lookup_symmetric(
						data, viewer, p_tag, p_ord);
					if (!h.found) continue;   // sleeping half — no live pair
					const int p_slot = h.ref.get_mol_idx();
					const EndState pe = resolve_end(h.src_idx, p_slot);
					const float2 p_pos =
						data.get_domain(h.src_idx)->molecules.position[p_slot];
					const int2 p_grid = grids[h.ref.get_domain_dir()];
					const float dx = (p_pos.x
						+ static_cast<float>(p_grid.x - s_grid.x)
						* core::config::domains::WIDTH_F) - s_pos.x;
					const float dy = (p_pos.y
						+ static_cast<float>(p_grid.y - s_grid.y)
						* core::config::domains::HEIGHT_F) - s_pos.y;
					const float r2 = dx * dx + dy * dy;
					const float r = r2 > 0.0f ? r2 * rsqrtf(r2) : 0.0f;
					if (mode == WALK_DEBT) {
						sum += 2.0f * pair_delta(r, se.type_old, static_cast<uint8_t>(k),
							pe.type_old, p_ord, se.liq_old, pe.liq_old);
					} else {
						if (pe.fate == TAIL_FATE_DIED) continue;   // its event paid
						const float share = (pe.fate == TAIL_FATE_MUTATED) ? 1.0f : 2.0f;
						const float d_old = pair_delta(r, se.type_old,
							static_cast<uint8_t>(k), pe.type_old, p_ord,
							se.liq_old, pe.liq_old);
						const float d_new = pair_delta(r, se.type_new,
							static_cast<uint8_t>(k), pe.type_new, p_ord,
							se.liq_new, pe.liq_new);
						sum += share * (d_new - d_old);
					}
				}
			}
			return sum;
		};

		const int limit = core::config::molecules::PER_DOMAIN_LIMIT;
		int count = static_cast<int>(domain->molecules_count);
		if (count > limit) count = limit;
		for (int w = 0; w < count; ++w) {
			const uint32_t v = lj_data.collision_verdict[w];
			if (v == VERDICT_NONE) continue;
			if (tail_verdict_fate(v, tick.rules) != TAIL_FATE_MUTATED) continue;

			float net = 0.0f;
			// (1) the dying partner's rupture debt (2→1, my side inherits).
			if (verdict_kind(v) == VERDICT_KIND_FUSION
				&& tick.rules[verdict_rule(v)].product_count == 1) {
				const data_set::mol_ref pref =
					data_set::mol_ref::from_raw(verdict_ref16(v));
				const uint8_t dir = pref.get_domain_dir();
				if (dir == igw::directions::SELF || neighbors.has_neighbor[dir]) {
					net -= walk_bonds(dir, pref.get_mol_idx(), WALK_DEBT);
				}
			}
			// (2) my own re-parameterization over surviving bonds.
			net += walk_bonds(static_cast<uint8_t>(igw::directions::SELF), w,
				WALK_REPARAM);

			if (net == 0.0f) continue;
			const long long dq = llrintf(net * ecfg::E_INT_INV_QUANTUM);
			if (dq == 0) continue;
			const data_set::e_int_t e0 = domain->molecules.e_int[w];
			if (dq > 0) {
				const unsigned long long sum = static_cast<unsigned long long>(e0)
					+ static_cast<unsigned long long>(dq);
				const bool sat = sum > 0xFFFFFFFFull;
				domain->molecules.e_int[w] = sat ? 0xFFFFFFFFu
					: static_cast<data_set::e_int_t>(sum);
				if (sat) {
					data.gpu_log.push_fields(core::log::BOND_EINT_SATURATE,
						data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
						static_cast<uint32_t>(w), static_cast<uint32_t>(dq), 0u);
				}
			} else {
				const unsigned long long need =
					static_cast<unsigned long long>(-dq);
				if (need <= e0) {
					domain->molecules.e_int[w] = e0
						- static_cast<data_set::e_int_t>(need);
				} else {
					// Unpayable: floor at 0 (the drained-debtor state is legal
					// — the lazy-birth ambiguity is drain-guarded, В2) + the
					// loud shortfall marker (the POOL_NEGATIVE class: a
					// legalized, logged leak — Δσ-capped, so it stays rare
					// and small).
					domain->molecules.e_int[w] = 0u;
					data.gpu_log.push_fields(core::log::BOND_REPARAM_SHORTFALL,
						data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
						static_cast<uint32_t>(w),
						static_cast<uint32_t>(need - e0), 0u);
				}
			}
		}
	}

	// E3 — dead-mark compaction, its OWN launch behind the stream barrier:
	// swap-with-last moves molecules, i.e. it is the one tail mutation that
	// relocates foreign-readable slots — it must not overlap ANY domain's
	// event pass. Serial thread-0 (the remove-machinery pattern ->
	// deterministic slot layout).
	//
	// Bonds × reactions R3 — the compaction MAINTAINS the bond catalog (the
	// former В7 machinery hole). The swapped-in donor may legally be a bonded
	// molecule of a solid (or a fresh product): its per-molecule planes
	// (bond_tag, liq, mol_to_sites) move with it, and its site_to_mol
	// backrefs are re-pointed — the next prep's row scatter reads the OLD
	// site_to_mol per live row (Phase S), so the backrefs are load-bearing.
	// The donor's rows themselves do NOT move (the span stays; the scatter
	// rebuilds the row space wholesale next prep — dead molecules' empty
	// rows stay as harmless orphans until then: no reader between the Tail
	// and the prep walks rows of a degree-0 molecule).
	//
	// Every FREED slot (>= the final count) is ZEROED: the scatter's Phase Z
	// only cleans [n_post, n_resident) and otherwise trusts the inductive
	// zero-tail invariant, and the S1 spawn appends write ONLY the tag —
	// stale donor planes in the tail would poison the next spawned batch.
	static __global__ void collision_tail_compact_kernel(
		KernelDataSet data,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		if (threadIdx.x != 0) return;
		data_set::Domain* domain = data.get_domain(domain_idx);
		if (domain == nullptr) return;
		data_set::LJWorkspace& lj_data =
			data.workspaces.workspace(domain_idx)->lj_data;
		if (lj_data.collision_has_events == 0) return;   // early exit (99%)
		uint8_t* dead = lj_data.collision_dead;
		data_set::BondCatalog* catalog = (data.domain_accessor.m_bond_off != 0u)
			? data.domain_accessor.bond_catalog(domain_idx) : nullptr;

		const int limit = core::config::molecules::PER_DOMAIN_LIMIT;
		int count = static_cast<int>(domain->molecules_count);
		if (count > limit) count = limit;

		// Part B pre-pass: a dying molecule may hold LIVE bond rows now (the
		// 2→1 non-inheritor) — zero them FULLY before the swaps, restoring
		// the part-A «dead are degree-0» invariant the compaction and the
		// next scatter stand on (a live-count row whose site_to_mol points
		// at a recycled slot would re-attach to the wrong molecule; a
		// zero-count row with stale tag bytes would break the canonical-
		// bytes discipline the dumps compare).
		if (catalog != nullptr) {
			constexpr int ROW_SLOTS = data_set::BondCatalog::ROW_SLOTS;
			for (int d0 = 0; d0 < count; ++d0) {
				if (!dead[d0]) continue;
				const data_set::Chunk span = catalog->mol_to_sites[d0];
				for (int k = 0; k < span.length; ++k) {
					const int row = span.start + k;
					if (row >= data_set::BondCatalog::SITE_ROWS) break;
					if (catalog->partner_count[row] == 0) continue;
					catalog->partner_count[row] = 0;
					for (int s = 0; s < ROW_SLOTS; ++s) {
						catalog->partner_tag[row][s] = 0;
						catalog->partner_ord[row][s] = 0;
					}
				}
			}
		}

		int i = 0;
		while (i < count) {
			if (dead[i]) {
				--count;
				if (i < count) {
					domain->molecules.copy_from(domain->molecules, count, i);
					dead[i] = dead[count];
					if (catalog != nullptr) {
						catalog->bond_tag[i] = catalog->bond_tag[count];
						catalog->liq[i] = catalog->liq[count];
						const data_set::Chunk span = catalog->mol_to_sites[count];
						catalog->mol_to_sites[i] = span;
						for (int k = 0; k < span.length; ++k) {
							// {mol, rank}: rank inside the span is k by the
							// scatter's Phase W construction.
							catalog->site_to_mol[span.start + k] = data_set::Chunk{
								static_cast<uint16_t>(i), static_cast<uint16_t>(k) };
						}
						catalog->bond_tag[count] = 0;
						catalog->liq[count] = 0;
						catalog->mol_to_sites[count] = data_set::Chunk{ 0, 0 };
					}
				} else if (catalog != nullptr) {
					// The dead one IS the last molecule — no swap; zero its
					// planes in place to keep the freed tail canonical.
					catalog->bond_tag[i] = 0;
					catalog->liq[i] = 0;
					catalog->mol_to_sites[i] = data_set::Chunk{ 0, 0 };
				}
			} else {
				++i;
			}
		}
		domain->molecules_count = static_cast<uint32_t>(count);
	}

	// ========================================================================
	// Phase: E2a0 (old-state snapshot) -> E2a1 (event pass) -> E2b (bond
	// ledger) -> E3 (compaction); each launch boundary is the stream barrier
	// the next pass's foreign reads stand on. Host-gated on the catalog like
	// the collision pass; dormant = zero launches; with the catalog live the
	// per-domain K2 event flag turns every pass into one read on the 99% of
	// updates with no events (owner directive). E2b additionally self-gates
	// on bond worlds. Per layer, between the narrow loop and the trailing
	// prep.
	// ========================================================================
	struct CollisionTailPhase {
		static void execute(const reactions::ReactionsTickInput& in,
			KernelDataSet& data,
			igw::DomainOffsets** offsets,
			int domains_count,
			cudaStream_t stream)
		{
			if (domains_count <= 0 || !in.active) return;
			nvtx3::scoped_range _nvtx{ "collision.tail" };

			collision_tail_snapshot_kernel<<<domains_count, 128, 0, stream>>>(
				data, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());

			collision_tail_execute_kernel<<<domains_count,
				TAIL_EXECUTE_BLOCK_SIZE, 0, stream>>>(
				data, in, offsets, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());

			collision_tail_book_kernel<<<domains_count, 32, 0, stream>>>(
				data, in, offsets, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());

			collision_tail_compact_kernel<<<domains_count, 32, 0, stream>>>(
				data, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
