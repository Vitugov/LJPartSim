#pragma once

#include <cuda_runtime.h>
#include "physics/reactions/reactions_state.h"
#include "core/substances/reaction_catalog.h"
#include "core/substances/substances_data.h"
#include "shared_structures.h"
#include "gcore/d_array.h"

namespace particle_craft::orchestration
{
	namespace phys_reactions = physics_engine::reactions;

	// ========================================================================
	// ReactionsController — owner-side home of the reaction rule machinery:
	// the GPU rule tables (host-compiled at init, §4; radii quantized with
	// the collision-pass floor scheme), assembled ONCE into the runtime
	// block. An empty catalog means runtime() is nullptr — the collision
	// pass and the tail executor are skipped entirely (structural dormancy).
	// ========================================================================
	class ReactionsController {
	public:
		// `energy` (E1): validated copy of SimSettings.physicsSettings.energy —
		// enabled + global c ride the tick into the tail executor (the ledger
		// deposit replaces the R7 kicks when on; off = legacy path bit-exact).
		// `bond` (inheritance, part B): bond.enabled promotes the inheritance
		// caps to HARD init rejects (the E1-promotion pattern — the mode is
		// known here): single-site participants only (v1) + the inheritor's
		// Δσ cap. A bond-free world skips both (legacy catalogs stay valid).
		ReactionsController(const substances::ReactionCatalog& catalog,
		                    const substances::SubstancesData& substances,
		                    const core::shared::EnergySettings& energy,
		                    const core::shared::BondSettings& bond,
		                    cudaStream_t sim_stream);
		~ReactionsController() = default;

		ReactionsController(const ReactionsController&) = delete;
		ReactionsController& operator=(const ReactionsController&) = delete;

		bool enabled() const { return m_enabled; }

		// 4A step 6: the runtime block (catalog tables + energy knobs) is
		// assembled ONCE at construction — the catalog is init-fixed. The WSM
		// copies it per live update and stamps its OWN update_index counter +
		// the thermal debug knobs onto the copy (the old per-tick assembly is
		// dead). nullptr = empty catalog (the entries are not materialized).
		const phys_reactions::ReactionsTickInput* runtime() const {
			return m_enabled ? &m_tick : nullptr;
		}

		// Event counters (collision plan step 3): device pointer to
		// { committed, dropped }, cumulative since init; nullptr when the
		// module is disabled. Consumed by the debug counter readback.
		const uint32_t* event_counters_dev() const {
			return m_enabled ? m_event_counters.data() : nullptr;
		}

	private:
		bool m_enabled = false;
		core::shared::EnergySettings m_energy{};   // validated at construction

		gcore::d_array<uint8_t> m_fusion_matrix;    // [types × types]
		gcore::d_array<uint8_t> m_fission_table;    // [types]
		gcore::d_array<uint8_t> m_participates;     // [types]
		gcore::d_array<phys_reactions::ReactionRuleGpu> m_rules;
		gcore::d_array<float>   m_mass_table;
		gcore::d_array<float>   m_moi_table;
		gcore::d_array<uint32_t> m_event_counters;   // [0] committed, [1] dropped
		// No per-domain arrays — collision notes/verdicts are fixed LJWorkspace
		// fields; the tail scratch time-shares the BasePairList slot (owned by igw).

		phys_reactions::ReactionsTickInput m_tick{};
	};
}
