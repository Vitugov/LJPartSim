#pragma once

#include <cuda_runtime.h>
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/collisions/collision_format.cuh"
#include "physics/reactions/reactions_state.h"
#include "physics/reactions/reaction_hashes.cuh"
#include "physics/helpers/frozen_skin.cuh"
#include "physics/bond/bond_degree.cuh"
#include "physics/bond/bond_dict_lookup.cuh"
#include "core/configs/energy_config.h"
#include "core/domain_offset.h"

namespace particle_craft::physics_engine::collisions
{
	// ========================================================================
	// Collision decision — pass 2 of the note scheme (plan §4a K2, §5).
	//
	// Each domain walks its OWN molecules, reads its own note, dereferences
	// the partner's note straight from the partner owner's workspace (cross-
	// domain READ — the snapshot-gather precedent) and decides:
	//   mutuality (ref16 points back with the inverted direction) ->
	//   gates on the CURRENT authoritative data (mine local, partner's by
	//   reference): distance (quantized, integer compare), rule matrix,
	//   bit A, rel-KE >= max(Ea, −ΔE), the constexpr λ filter, the symmetric
	//   pair draw over stable identities -> verdict[my slot].
	//
	// Byte-symmetric by construction: both owners read the SAME two notes and
	// the SAME two authoritative molecule records; every expression below is
	// written orientation-independent (squares of differences, commutative
	// mu, sorted-pair draw). The fusion distance gate uses min(my dist, the
	// partner's dist): under the BasePairList 132-partner cap the two scans may see
	// slightly different pair sets, so the per-note minima can differ — the
	// min of the two notes is the true pair minimum and is trivially
	// symmetric (verdict divergence would otherwise consume reactants without
	// placement).
	//
	// Fission (owner decision 2026-07-09): the impact channel takes the
	// collision partner from the note as THE impactor — checked for
	// NON-MUTUAL notes too (the hit physically happened even if the partner
	// "chose someone else"); the stochastic channel is unconditional;
	// fusion-first suppresses fission on a molecule with a landed fusion
	// verdict. Frozen partners never enter notes (K1 filters), so the
	// impact channel never sees the skin — propose parity.
	// ========================================================================

	static constexpr int DECIDE_BLOCK_SIZE = 128;

	// Placer canon (plan §5): "my molecule is the smaller side" — a STRICT
	// total order over (stable identity, position bits, owner grid, slot).
	// Both owners evaluate it with swapped arguments over byte-identical
	// inputs -> complementary answers, always exactly one placer. The slot
	// fallback only triggers for two molecules of ONE domain with identical
	// position bits (slots always differ).
	__device__ __forceinline__
	bool first_is_placer(
		const uint32_t id_a, const uint32_t id_b,
		const float2 pos_a, const float2 pos_b,
		const int2 grid_a, const int2 grid_b,
		const uint16_t slot_a, const uint16_t slot_b)
	{
		if (id_a != id_b) return id_a < id_b;
		const uint32_t ax = __float_as_uint(pos_a.x), bx = __float_as_uint(pos_b.x);
		if (ax != bx) return ax < bx;
		const uint32_t ay = __float_as_uint(pos_a.y), by = __float_as_uint(pos_b.y);
		if (ay != by) return ay < by;
		if (grid_a.x != grid_b.x) return grid_a.x < grid_b.x;
		if (grid_a.y != grid_b.y) return grid_a.y < grid_b.y;
		return slot_a < slot_b;
	}

	static __global__ void collision_decide_kernel(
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
		const igw::DomainNeighbors& neighbors = data.domains_neighbors[domain_idx];

		__shared__ data_set::Domain* sh_domains[igw::directions::COUNT];
		__shared__ const uint32_t* sh_notes[igw::directions::COUNT];
		__shared__ uint32_t sh_masks[igw::directions::COUNT];
		__shared__ int2 sh_grid[igw::directions::COUNT];
		// The tail's early-exit lever (owner directive): zeroed here, set on
		// any non-NONE verdict below — E2a0/E2a1/E2b/E3 read it first.
		if (threadIdx.x == 0) lj_data.collision_has_events = 0;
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
			sh_grid[threadIdx.x] = has
				? offsets[n_idx]->domain_offset : make_int2(0, 0);
		}
		__syncthreads();

		const int limit = core::config::molecules::PER_DOMAIN_LIMIT;
		int count = static_cast<int>(domain->molecules_count);
		if (count > limit) count = limit;
		const int types = tick.types;   // the fusion matrix stride = catalog type count
		const uint32_t my_mask = sh_masks[igw::directions::SELF];
		const int2 my_grid = sh_grid[igw::directions::SELF];

		for (int i = threadIdx.x; i < count; i += blockDim.x)
		{
			uint32_t verdict = VERDICT_NONE;

			const float2 my_pos = domain->molecules.position[i];
			const data_set::MolType my_word = domain->molecules.molecule_type_id[i];
			const uint16_t my_type = my_word.index();
			const data_set::lambda_t my_lambda = domain->molecules.lambda[i];
			// Eligibility (propose parity): mature (R10, compile-switchable) +
			// non-frozen + participates + bit A clear. Bonded molecules ARE
			// eligible since the inheritance package (part B) — the part-A
			// interim gate «bonded ⇒ нереагентен» is lifted: a bonded
			// inheritor mutates in place keeping its bonds, a bonded dying
			// reagent pays the rupture debt through the energy gate below.
			// Freshness by the ring constitution still holds: K2 last, the
			// narrow loop never mutates the catalog.
			const bool eligible =
				(rcfg::IMMATURE_MOLECULES_REACT || !my_lambda.is_active())
				&& !frozen_skin::is_frozen_position(my_mask, my_pos)
				&& !my_word.reaction_blocked()
				&& tick.participates[my_type] != 0;

			if (eligible)
			{
				const uint32_t note = lj_data.collision_notes[i];
				const float2 my_vel = domain->molecules.velocity[i];
				const float my_mass = tick.mass_table[my_type];
				const uint32_t my_id =
					reactions::stable_identity(my_grid, my_pos, my_type);

				// ---- partner decode (may be absent / non-mutual) ----
				bool partner_ok = false;
				bool mutual = false;
				bool n_mature = false;
				bool n_participating = false;
				uint16_t n_type = 0;
				uint16_t gate_dist_q = 0xFFFFu;
				float rel_ke = 0.0f;
				float pair_e_int = 0.0f;   // E2: the pair's buffers (gate on only)
				float2 n_pos = make_float2(0.0f, 0.0f);
				uint8_t dir = 0;
				uint16_t n_slot = 0;

				if (note != NOTE_NONE) {
					const data_set::mol_ref pref =
						data_set::mol_ref::from_raw(note_ref16(note));
					dir = pref.get_domain_dir();
					n_slot = pref.get_mol_idx();
					const data_set::Domain* nd = sh_domains[dir];
					const uint32_t* n_notes = sh_notes[dir];
					if (nd != nullptr && n_notes != nullptr) {
						partner_ok = true;
						const data_set::MolType n_word =
							nd->molecules.molecule_type_id[n_slot];
						n_type = n_word.index();
						n_pos = nd->molecules.position[n_slot];
						const float2 n_vel = nd->molecules.velocity[n_slot];
						const data_set::lambda_t n_lambda =
							nd->molecules.lambda[n_slot];
						n_mature = !n_lambda.is_active();
						n_participating = !n_word.reaction_blocked()
							&& tick.participates[n_type] != 0;

						// rel-KE — orientation-independent expression: squares
						// of differences + commutative mu -> identical bits on
						// both sides.
						const float dvx = n_vel.x - my_vel.x;
						const float dvy = n_vel.y - my_vel.y;
						const float n_mass = tick.mass_table[n_type];
						const float mu = my_mass * n_mass / (my_mass + n_mass);
						rel_ke = 0.5f * mu * (dvx * dvx + dvy * dvy);

						// Mutuality: the partner's note points back at me with
						// the inverted 3x3 offset (invert(SELF) = SELF).
						const uint32_t n_note = n_notes[n_slot];
						const uint16_t expected_back = data_set::mol_ref(
							igw::directions::opposite_idx(dir),
							static_cast<uint16_t>(i)).get_raw();
						if (n_note != NOTE_NONE
							&& note_ref16(n_note) == expected_back) {
							mutual = true;
							const uint16_t my_dq = note_dist_q16(note);
							const uint16_t n_dq = note_dist_q16(n_note);
							gate_dist_q = (my_dq < n_dq) ? my_dq : n_dq;
							// E2 (energy design §4.1): the fusion gate is
							// buffer-inclusive when the energy feature is on —
							// it examines the sum the exchange CONSERVES, so
							// the verdict is exchange-invariant by
							// construction. INTEGER sum first (commutative —
							// bit-agreed across the seam); gate off reads
							// nothing (§6).
							if (tick.energy_enabled) {
								const unsigned long long e_sum =
									static_cast<unsigned long long>(
										domain->molecules.e_int[i])
									+ nd->molecules.e_int[n_slot];
								pair_e_int = static_cast<float>(e_sum)
									* core::config::energy::E_INT_QUANTUM;
							}
						}
					}
				}

				// ---- fusion (mutual pairs only) ----
				if (mutual
					&& (rcfg::IMMATURE_MOLECULES_REACT || n_mature)
					&& n_participating)
				{
					const uint8_t rule_idx =
						tick.fusion_matrix[my_type * types + n_type];
					if (rule_idx != rcfg::RULE_NONE) {
						const reactions::ReactionRuleGpu rule = tick.rules[rule_idx];
						if (gate_dist_q <= rule.radius_q16) {
							const uint32_t n_id = reactions::stable_identity(
								sh_grid[dir], n_pos, n_type);
							// Inheritance role (part B): the rule's first
							// reagent's side inherits (mutates in place);
							// same-type pairs tie-break by the strict total
							// order — complementary answers on both sides.
							const bool inherit_mine = (my_type != n_type)
								? (my_type == rule.reagent_a)
								: first_is_placer(my_id, n_id, my_pos, n_pos,
									my_grid, sh_grid[dir],
									static_cast<uint16_t>(i), n_slot);
							// Rupture debt (part B decision 6): a 2→1 fusion
							// kills the non-inheritor — its live bond set must
							// be paid for by the event's energy (sublimation
							// heat enters the activation, §4c). A 2→2 fusion
							// mutates both nodes — nobody dies, no debt. Zero
							// outside bond worlds and for degree-0 dying (the
							// cheap pre-check). Seam-symmetric bits: the
							// helper works in the dying side's home frame
							// with a window-independent duplicate tie-break.
							float debt = 0.0f;
							if (rule.product_count == 1
								&& data.domain_accessor.m_bond_off != 0u) {
								const uint8_t dying_dir = inherit_mine
									? dir : static_cast<uint8_t>(igw::directions::SELF);
								const int dying_slot = inherit_mine
									? static_cast<int>(n_slot) : i;
								if (bond::molecule_is_bonded(data.domain_accessor,
										neighbors.neighbor_indices[dying_dir],
										dying_slot)) {
									const bond::DictViewer viewer{
										&data.workspaces.bond(domain_idx)->dict,
										lj_data.win_molecular.mol_refs,
										&neighbors, sh_grid };
									debt = bond::bond_react_death_debt(data,
										viewer, dying_dir, dying_slot);
								}
							}
							// Endo rules ride the inelastic sink: gate on
							// max(Ea, −ΔE) (F13 §3.1 physics note) + the
							// rupture debt. With the energy feature on the
							// examined sum includes the pair's buffers
							// (pair_e_int = 0 otherwise).
							const float gate = fmaxf(rule.activation_energy,
								-rule.delta_e) + debt;
							if (rel_ke + pair_e_int >= gate) {
								bool pass = true;
								if (rule.probability < 1.0f) {
									pass = reactions::pair_draw(tick.world_seed,
										tick.update_index, my_id, n_id)
										< rule.probability;
								}
								if (pass) {
									verdict = make_fusion_verdict(
										note_ref16(note), rule_idx);
									if (inherit_mine) {
										verdict |= VERDICT_INHERIT_FLAG;
									}
								}
							}
						}
					}
				}

				// ---- fission (fusion-first: a landed fusion suppresses it) ----
				const uint8_t fission_rule = tick.fission_table[my_type];
				if (verdict == VERDICT_NONE && fission_rule != rcfg::RULE_NONE)
				{
					const reactions::ReactionRuleGpu frule = tick.rules[fission_rule];
					bool fire = false;
					bool thermal = false;
					if (!tick.energy_enabled) {
						// Impact channel (legacy, bit-exact when buffers are
						// off): the collision partner IS the impactor —
						// mutuality NOT required (the hit happened either
						// way). Site distance vs the compile-time contact
						// radius (§7.2).
						fire = partner_ok
							&& (rcfg::LAMBDA_GHOST_PARTICIPATE_IN_REACTIONS || n_mature)
							&& note_dist_q16(note) <= CONTACT_RADIUS_Q16
							&& rel_ke >= frule.dissociation_energy;
					} else {
						// E4 (energy design §8): buffers ON — the THERMAL
						// channel REPLACES impact (one mechanism per mode):
						// self-decay from the internal energy, no partner at
						// all. TWO DECOUPLED pieces (fissioncal finding):
						// the guard is the FIXED sufficiency check
						// e >= E_diss (bookkeeping: the committed event pays
						// E_diss — always covered, cascades structurally
						// impossible), and the tunable Arrhenius slope rides
						// the Boltzmann-like factor exp(−K_T·E_diss/e) with
						// the buffer as the temperature reservoir (§8:
						// термо ∝ exp(−E′/⟨E_int⟩), E′ = K_T·E_diss). The
						// factor carries a usable slope when the operating
						// point holds <E_int> at/above E_diss — below that
						// the guard tail dominates and the channel dies out
						// (c-knob semantics: §8 "c = 0 kills activation").
						const float e_own = static_cast<float>(
							domain->molecules.e_int[i])
							* core::config::energy::E_INT_QUANTUM;
						if (e_own >= frule.dissociation_energy) {
							const float p = tick.thermal_prefactor
								* expf(-tick.thermal_threshold_scale
									* frule.dissociation_energy / e_own);
							thermal = reactions::hash_to_unit_float(
								reactions::hash_combine(reactions::hash_combine(
									tick.world_seed ^ tick.update_index, my_id),
									0x7E44A17u))
								< p;
							fire = thermal;
						}
					}
					// Stochastic channel — partnerless. LEGACY: mode-orthogonal,
					// pays nothing (its energetics ride the rule ΔE, balance
					// open by design). E1 (variant B, owner 2026-07-15): the
					// stochastic draw is a SECOND TRIGGER of the THERMAL
					// mechanism — same sufficiency guard, fires a THERMAL
					// verdict so the executor pays E_diss out of the buffer
					// (unified rule balance ΔE − E_diss; a spontaneous decay
					// cannot create bond-breaking energy for free).
					if (!fire && frule.rate_per_step > 0.0f) {
						bool sufficient = true;
						if (tick.energy_enabled) {
							const float e_own_rate = static_cast<float>(
								domain->molecules.e_int[i])
								* core::config::energy::E_INT_QUANTUM;
							sufficient = (e_own_rate >= frule.dissociation_energy);
						}
						if (sufficient) {
							fire = reactions::hash_to_unit_float(
								reactions::hash_combine(reactions::hash_combine(
									tick.world_seed ^ tick.update_index, my_id),
									0x51EDA1Eu))
								< frule.rate_per_step;
							if (fire && tick.energy_enabled) thermal = true;
						}
					}
					if (fire) {
						verdict = thermal
							? make_thermal_fission_verdict(fission_rule)
							: make_fission_verdict(fission_rule);
					}
				}
			}

			lj_data.collision_verdict[i] = verdict;
			if (verdict != VERDICT_NONE) {
				atomicOr(&lj_data.collision_has_events, 1);
			}
		}
	}
}
