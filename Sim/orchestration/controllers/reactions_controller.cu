#include "orchestration/controllers/reactions_controller.h"
#include "core/configs/reactions_config.h"
#include "core/configs/molecules_config.h"
#include "core/configs/bond_wca_config.h"
#include "physics/collisions/collision_format.cuh"
#include "physics/debug_flags.h"
#include "gcore/cuda_error_check.h"
#include "gcore/log_macro.h"
#include <cmath>
#include <format>
#include <stdexcept>
#include <vector>

namespace particle_craft::orchestration
{
	namespace rcfg = core::config::reactions;

	ReactionsController::ReactionsController(const substances::ReactionCatalog& catalog,
	                                         const substances::SubstancesData& substances,
	                                         const core::shared::EnergySettings& energy,
	                                         const core::shared::BondSettings& bond,
	                                         cudaStream_t /*sim_stream*/)
	{
		// E1 energy buffers: validate ONLY when enabled (FieldsController
		// pattern) — a zeroed struct is the legal "off" default everywhere.
		// (c moved to the catalog — its bounds are the substances validator's
		// job since v3; only β remains a settings knob.)
		if (energy.enabled != 0) {
			// β = 0 is LEGAL (owner 2026-08-05, the honest-zero probe): the
			// energy subsystem stays wired (bond worlds require it) but the
			// X1/X2 launch gate in the WSM reads beta > 0 — zero launches,
			// bit-exact dormancy (the record-gate doctrine).
			if (!(std::isfinite(energy.exchangeBeta) &&
			      energy.exchangeBeta >= 0.0f && energy.exchangeBeta <= 1.0f)) {
				throw std::runtime_error(
					"ReactionsController: energy.exchangeBeta must be in [0, 1]");
			}
		}
		m_energy = energy;

		m_enabled = !catalog.empty();
		if (!m_enabled) return;

		// The GPU rule tables are sized by the CATALOG (type palette package,
		// 2026-10-23): fusion[types x types] u8, fission/participates/mass/moi
		// [types]. ReactionRuleGpu still carries u8 product / reagent ids, so a
		// reactions world is capped at 256 molecule types until the reactions
		// package widens them (docs/type_palette_plan.md §8) — a LOUD reject,
		// never a silent truncation.
		const int types = substances.molecule_types_count;
		if (types > 256) {
			throw std::runtime_error(std::format(
				"ReactionsController: {} molecule types in a reactions world — the "
				"GPU rule records carry u8 type ids (max 256); widen them before "
				"loading a larger catalog with reactions", types));
		}
		const auto& defs = catalog.get_reactions();

		// Stock-chemistry promotion (variant B, owner 2026-07-15): in E1
		// every fission pays E_diss (thermal + the rate trigger), so the
		// fission books MUST close: E(c) − Σ E(products) == ΔE − E_diss.
		// The pure validator only WARNS (it cannot know the world's energy
		// mode; legacy catalogs stay valid with an open balance) — here the
		// mode IS known, so a mismatch is a hard init reject.
		if (energy.enabled != 0) {
			const auto chem = [&](const int t) -> double {
				return (t >= 0 && t < substances.molecule_types_count)
					? substances.molecule_types[t].chemicalEnergy : 0.0;
			};
			for (const auto& def : defs) {
				if (def.is_fusion) continue;
				double lhs = chem(def.reactant_c);
				for (const int p : def.products) lhs -= chem(p);
				const double rhs = static_cast<double>(def.delta_e)
					- static_cast<double>(def.dissociation_energy);
				if (std::abs(lhs - rhs) > 1e-3) {
					throw std::runtime_error(std::format(
						"ReactionsController: fission rule '{}' energy books "
						"disagree in E1 (deltaE - dissociationEnergy = {} vs "
						"chemicalEnergy(c) - sum(products) = {})",
						def.name, rhs, lhs));
				}
			}
		}

		// Inheritance caps (part B, bond_inheritance_plan.md; the same
		// promotion pattern as the E1 block above — bond.enabled means the
		// mode is known, so the caps are HARD init rejects):
		//   v1: every participant of every rule is SINGLE-SITE — an in-place
		//   mutation with a different site count would corrupt the catalog's
		//   row space until the next scatter;
		//   Δσ: the inheritor (first-per-rule reagent -> first product) keeps
		//   its live bonds through the mutation and λ never enters the bond
		//   forces — the cap bounds the instant force step on its partners.
		if (bond.enabled != 0) {
			const auto site_count = [&](const int t) -> int {
				return (t >= 0 && t < substances.molecule_types_count)
					? substances.molecule_types[t].ljPotentials.count : 0;
			};
			const auto sigma_of = [&](const int t) -> float {
				const auto& lj = substances.molecule_types[t].ljPotentials;
				return substances.lj_types[lj.moleculeLj[0].ljType].sigma;
			};
			for (const auto& def : defs) {
				std::vector<int> participants;
				if (def.is_fusion) {
					participants = { def.reactant_a, def.reactant_b };
				} else {
					participants = { def.reactant_c };
				}
				for (const int p : def.products) participants.push_back(p);
				for (const int t : participants) {
					if (site_count(t) != 1) {
						throw std::runtime_error(std::format(
							"ReactionsController: rule '{}' has a multi-site "
							"participant (type {}) in a bond world — the v1 "
							"inheritance contract requires single-site "
							"reagents and products (in-place mutation keeps "
							"the catalog row space valid)", def.name, t));
					}
				}
				const int inheritor_old = def.is_fusion ? def.reactant_a : def.reactant_c;
				const int inheritor_new = def.products[0];
				const float s_old = sigma_of(inheritor_old);
				const float s_new = sigma_of(inheritor_new);
				if (std::abs(s_new - s_old)
					> core::config::bondwca::BOND_INHERIT_SIGMA_CAP * s_old) {
					throw std::runtime_error(std::format(
						"ReactionsController: rule '{}' mutates the inheritor's "
						"sigma {} -> {} — beyond the BOND_INHERIT_SIGMA_CAP "
						"fraction {} of the old sigma (the bonded partners see "
						"the new pair parameters instantly; a larger step is a "
						"force spike on the lattice)", def.name, s_old, s_new,
						core::config::bondwca::BOND_INHERIT_SIGMA_CAP));
				}
			}
		}

		std::vector<uint8_t> fusion(static_cast<size_t>(types) * types, rcfg::RULE_NONE);
		std::vector<uint8_t> fission(types, rcfg::RULE_NONE);
		std::vector<uint8_t> participates(types, 0);
		std::vector<phys_reactions::ReactionRuleGpu> rules;
		rules.reserve(defs.size());

		for (const auto& def : defs) {
			phys_reactions::ReactionRuleGpu gpu{};
			gpu.radius_sq = def.reaction_radius * def.reaction_radius;
			// Collision pass (v2): the SAME floor quantizer as the note dist² —
			// the decision gate is then an integer compare, bit-agreed on both
			// sides of every seam (plan §4a step 4).
			gpu.radius_q16 = physics_engine::collisions::quantize_dist_sq(gpu.radius_sq);
			gpu.activation_energy = def.activation_energy;
			gpu.probability = def.probability;
			gpu.delta_e = def.delta_e;
			gpu.dissociation_energy = def.dissociation_energy;
			gpu.rate_per_step = def.rate_per_step;
			gpu.product_count = static_cast<uint8_t>(def.products.size());
			gpu.product_a = static_cast<uint8_t>(def.products[0]);
			gpu.product_b = (def.products.size() > 1)
				? static_cast<uint8_t>(def.products[1]) : 0;
			// Inheritance canon (part B): the first-per-rule reagent.
			gpu.reagent_a = static_cast<uint8_t>(
				def.is_fusion ? def.reactant_a : def.reactant_c);
			const uint8_t rule_idx = static_cast<uint8_t>(rules.size());
			rules.push_back(gpu);

			if (def.is_fusion) {
				fusion[static_cast<size_t>(def.reactant_a) * types + def.reactant_b] = rule_idx;
				fusion[static_cast<size_t>(def.reactant_b) * types + def.reactant_a] = rule_idx;
				participates[def.reactant_a] = 1;
				participates[def.reactant_b] = 1;
			} else {
				fission[def.reactant_c] = rule_idx;
				participates[def.reactant_c] = 1;
			}
		}

		std::vector<float> masses(types, 1.0f), mois(types, 0.0f);
		for (int i = 0; i < substances.molecule_types_count && i < types; ++i) {
			masses[i] = substances.molecule_types[i].mass;
			mois[i] = substances.molecule_types[i].momentOfInertia;
		}

		m_fusion_matrix.allocate(fusion.size());
		m_fission_table.allocate(fission.size());
		m_participates.allocate(participates.size());
		m_rules.allocate(rules.size());
		m_mass_table.allocate(masses.size());
		m_moi_table.allocate(mois.size());
		// Event counters (collision plan step 3): [0] committed, [1] dropped —
		// cumulative since init, zeroed once here.
		m_event_counters.allocate(2);
		CHECK_CUDA_ERROR(cudaMemset(m_event_counters.data(), 0,
			2 * sizeof(uint32_t)));
		CHECK_CUDA_ERROR(cudaMemcpy(m_fusion_matrix.data(), fusion.data(),
			fusion.size(), cudaMemcpyHostToDevice));
		CHECK_CUDA_ERROR(cudaMemcpy(m_fission_table.data(), fission.data(),
			fission.size(), cudaMemcpyHostToDevice));
		CHECK_CUDA_ERROR(cudaMemcpy(m_participates.data(), participates.data(),
			participates.size(), cudaMemcpyHostToDevice));
		CHECK_CUDA_ERROR(cudaMemcpy(m_rules.data(), rules.data(),
			rules.size() * sizeof(phys_reactions::ReactionRuleGpu), cudaMemcpyHostToDevice));
		CHECK_CUDA_ERROR(cudaMemcpy(m_mass_table.data(), masses.data(),
			masses.size() * sizeof(float), cudaMemcpyHostToDevice));
		CHECK_CUDA_ERROR(cudaMemcpy(m_moi_table.data(), mois.data(),
			mois.size() * sizeof(float), cudaMemcpyHostToDevice));

		LOG_MESSAGE("ReactionsController: {} rules compiled", rules.size());

		// 4A step 6: the runtime block is assembled ONCE (init-fixed
		// catalog). update_index, the thermal debug knobs and `active` are
		// stamped by the WSM onto its per-update COPY — never here.
		// D3: no workspace allocation — the tail scratch aliases the LJ
		// BasePairList slot in DomainWorkspace (igw-owned aux).
		m_tick.fusion_matrix = m_fusion_matrix.data();
		m_tick.fission_table = m_fission_table.data();
		m_tick.participates = m_participates.data();
		m_tick.rules = m_rules.data();
		m_tick.mass_table = m_mass_table.data();
		m_tick.moi_table = m_moi_table.data();
		m_tick.event_counters = m_event_counters.data();
		m_tick.types = types;
		// E1: the gate only — the tail deposit reads the products' per-type c
		// from the fp16 lookup (catalog v3); β is the E2 exchange's knob.
		m_tick.energy_enabled = (m_energy.enabled != 0);
	}
}
