#pragma once

#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>
#include <cuda_fp16.h>
#include "core/substances/substances_data.h"
#include "core/configs/energy_config.h"
#include "core/configs/bond_wca_config.h"
#include "data_set/structures/catalog_tables.h"
#include "data_set/primitives/half.h"
#include "orchestration/init/lookup_builders_error_checkers.h"


namespace particle_craft::lookup {

	// ========================================================================
	// Builders of the RUNTIME-SIZED catalog tables (CatalogTables): one
	// vector per quantity, indexed by the GLOBAL type id, no TYPES_LIMIT
	// anywhere (the only limit still enforced is the per-type site count).
	// ONE derivation per quantity — the window palette copies these bytes.
	// ========================================================================

	// ---- per-molecule-type value traits ----

	struct InverseMassTraits {
		static float value(const substances::SubstancesData& data, int mol_type) {
			return 1.0f / data.molecule_types[mol_type].mass;
		}
	};

	struct InverseMomentOfInertiaTraits {
		static float value(const substances::SubstancesData& data, int mol_type) {
			const float moment_of_inertia = data.molecule_types[mol_type].momentOfInertia;
			// Single-site molecules carry no rotational inertia — 0 disables torque.
			return (moment_of_inertia > 0.0f) ? (1.0f / moment_of_inertia) : 0.0f;
		}
	};

	struct MaxLjRadiusTraits {
		static float value(const substances::SubstancesData& data, int mol_type) {
			const auto& mol_lj = data.molecule_types[mol_type].ljPotentials;
			check_molecule_lj_limit_exceeded("CatalogMaxLjRadiusBuilder", mol_type, mol_lj.count);

			float max_radius = 0.0f;
			for (int lj_idx = 0; lj_idx < mol_lj.count; ++lj_idx) {
				const auto& lj = mol_lj.moleculeLj[lj_idx];
				const float radius = std::sqrtf(lj.relativePosX * lj.relativePosX +
				                                lj.relativePosY * lj.relativePosY);
				max_radius = std::fmaxf(max_radius, radius);
			}
			return max_radius;
		}
	};

	struct ChemicalEnergyTraits {
		static float value(const substances::SubstancesData& data, int mol_type) {
			return data.molecule_types[mol_type].chemicalEnergy;
		}
	};

	// Catalog v3 §2.3: per-molecule c, quantized to fp16 at the bake (the
	// float value was validated against [0.01, 100] BEFORE quantization).
	struct HeatCapacityTraits {
		static __half value(const substances::SubstancesData& data, int mol_type) {
			return data_set::primitives::HalfPolicy::make(
				data.molecule_types[mol_type].heatCapacity);
		}
	};

	// liq(E_buf) boundary table (catalog v3 §2.3 / §4): the ABSOLUTE
	// author-declared melt window from substances.json —
	//   E_bound(type) = T_bound * c(type)
	// converted to raw e_int quanta here so the bake kernel stays two FLOPs
	// per site. The engine derives NOTHING (the no-defaults policy §1.2).
	//
	// bondable == false -> the SATURATING encoding (П1): bounds chosen so the
	// bake yields LIQ_FULL for EVERY e_int >= 0 — liq ≡ 1 as a constant, no
	// flag check anywhere in the hot path.
	//
	// A degenerate bondable span is IMPOSSIBLE by the §3 validators
	// (0.01 <= c, T_lo < T_hi); the throw below is a tripwire, not a path.
	struct LiqBoundsTraits {
		static data_set::LiqBounds value(const substances::SubstancesData& data, int mol_type) {
			namespace ecfg = core::config::energy;
			const auto& mt = data.molecule_types[mol_type];

			if (!mt.bondable) {
				return data_set::LiqBounds{
					-1.0f, static_cast<float>(data_set::LIQ_FULL) };
			}

			const float e_low_raw = mt.meltTLo * mt.heatCapacity * ecfg::E_INT_INV_QUANTUM;
			const float e_high_raw = mt.meltTHi * mt.heatCapacity * ecfg::E_INT_INV_QUANTUM;
			const float span_raw = e_high_raw - e_low_raw;
			if (!(span_raw > 0.0f)) {
				throw std::runtime_error(
					"CatalogLiqBoundsBuilder: degenerate melt window for type "
					+ std::to_string(mol_type)
					+ " — impossible past the catalog validator (T_lo < T_hi, c >= 0.01)");
			}
			return data_set::LiqBounds{ e_low_raw,
				static_cast<float>(data_set::LIQ_FULL) / span_raw };
		}
	};

	// ---- per-LJ-type value traits ----

	// The per-LJ-type force parameters.
	struct LJPotentialTraits {
		static data_set::LJPotential value(const substances::SubstancesData& data, int lj_type) {
			const auto& lj = data.lj_types[lj_type];

			// Compute sqrt(24 * eps)
			const float eps_24_sqrt_value = std::sqrt(24.0f * lj.eps);

			// Compute sigma / 2
			const float sigma_half_value = lj.sigma / 2.0f;

			return data_set::LJPotential(eps_24_sqrt_value, sigma_half_value, data_set::lambda_t());
		}
	};

	// П3 bake (bond_physics_spec §2.2): catalog bond{eps_B, alpha_bar} ->
	// the three factorized per-site scalars. alpha_abs_half = ᾱ/(2σ) — the
	// σ-relative catalog form is re-derived here on every load, so editing a
	// substance's sigma re-scales its absolute channel width automatically.
	struct LJBondScalarsTraits {
		static data_set::LJBondScalars value(const substances::SubstancesData& data, int lj_type) {
			const auto& lj = data.lj_types[lj_type];
			data_set::LJBondScalars s{ 0.0f, 0.0f, 0.0f };
			// The wall scale is the UNIVERSAL constant (owner verdict
			// 2026-08-05): sqrt products give ε_wall_AB ≡ EPS_WALL for
			// every pair, mixed included. See the constant's comment in
			// bond_wca_config.h for the history (the old
			// `has_bond ? eps_B : eps` bake versus the f7ffba8 budget).
			s.sqrt_w = std::sqrt(core::config::bondwca::EPS_WALL);
			if (lj.has_bond) {
				s.sqrt_eps_B = std::sqrt(lj.eps_B);
				s.alpha_abs_half = lj.alpha_bar / (2.0f * lj.sigma);
			}
			return s;
		}
	};

	// ---- generic array builders ----

	// One value per molecule type. Traits: static T value(const SubstancesData&, int mol_type).
	template<class T, class Traits>
	struct PerMolTypeArrayBuilder {
		using ElementType = T;
		using ArgType = substances::SubstancesData;

		static std::vector<T> build(const ArgType& data) {
			std::vector<T> out;
			out.reserve(static_cast<size_t>(data.molecule_types_count));
			for (int t = 0; t < data.molecule_types_count; ++t) {
				out.push_back(Traits::value(data, t));
			}
			return out;
		}
	};

	// One value per LJ type. Traits: static T value(const SubstancesData&, int lj_type).
	template<class T, class Traits>
	struct PerLJTypeArrayBuilder {
		using ElementType = T;
		using ArgType = substances::SubstancesData;

		static std::vector<T> build(const ArgType& data) {
			std::vector<T> out;
			out.reserve(static_cast<size_t>(data.lj_types_count));
			for (int t = 0; t < data.lj_types_count; ++t) {
				out.push_back(Traits::value(data, t));
			}
			return out;
		}
	};

	// ---- the sites CSR ----

	// site_base[t] = exclusive prefix over lj counts, [mol_types + 1] entries.
	struct CatalogSiteBaseBuilder {
		using ElementType = uint32_t;
		using ArgType = substances::SubstancesData;

		static std::vector<uint32_t> build(const ArgType& data) {
			std::vector<uint32_t> out(static_cast<size_t>(data.molecule_types_count) + 1, 0u);
			uint32_t cursor = 0;
			for (int t = 0; t < data.molecule_types_count; ++t) {
				const int lj_cnt = data.molecule_types[t].ljPotentials.count;
				check_molecule_lj_limit_exceeded("CatalogSiteBaseBuilder", t, lj_cnt);
				out[static_cast<size_t>(t)] = cursor;
				cursor += static_cast<uint32_t>(lj_cnt);
			}
			out.back() = cursor;
			return out;
		}
	};

	// Per-site rows in CSR order. Traits: static T value(const MoleculeLJ&).
	template<class T, class Traits>
	struct CatalogSiteArrayBuilder {
		using ElementType = T;
		using ArgType = substances::SubstancesData;

		static std::vector<T> build(const ArgType& data) {
			std::vector<T> out;
			for (int t = 0; t < data.molecule_types_count; ++t) {
				const auto& mol_lj = data.molecule_types[t].ljPotentials;
				check_molecule_lj_limit_exceeded("CatalogSiteArrayBuilder", t, mol_lj.count);
				for (int i = 0; i < mol_lj.count; ++i) {
					out.push_back(Traits::value(mol_lj.moleculeLj[i]));
				}
			}
			return out;
		}
	};

	struct CatalogSiteRelPosTraits {
		static data_set::rel_pos_t value(const substances::MoleculeLJ& lj) {
			return data_set::rel_pos_t{ lj.relativePosX, lj.relativePosY };
		}
	};
	struct CatalogSiteLjTypeTraits {
		static uint16_t value(const substances::MoleculeLJ& lj) {
			return static_cast<uint16_t>(lj.ljType);
		}
	};

	using CatalogSiteRelPosBuilder  = CatalogSiteArrayBuilder<data_set::rel_pos_t, CatalogSiteRelPosTraits>;
	using CatalogSiteLjTypeBuilder  = CatalogSiteArrayBuilder<uint16_t, CatalogSiteLjTypeTraits>;

	using CatalogInvMassBuilder        = PerMolTypeArrayBuilder<float, InverseMassTraits>;
	using CatalogInvMoiBuilder         = PerMolTypeArrayBuilder<float, InverseMomentOfInertiaTraits>;
	using CatalogMaxLjRadiusBuilder    = PerMolTypeArrayBuilder<float, MaxLjRadiusTraits>;
	using CatalogChemicalEnergyBuilder = PerMolTypeArrayBuilder<float, ChemicalEnergyTraits>;
	using CatalogHeatCapacityBuilder   = PerMolTypeArrayBuilder<__half, HeatCapacityTraits>;
	using CatalogLiqBoundsBuilder      = PerMolTypeArrayBuilder<data_set::LiqBounds, LiqBoundsTraits>;

	using CatalogPotentialBuilder      = PerLJTypeArrayBuilder<data_set::LJPotential, LJPotentialTraits>;
	using CatalogBondScalarsBuilder    = PerLJTypeArrayBuilder<data_set::LJBondScalars, LJBondScalarsTraits>;
}
