#pragma once

#include <cuda_runtime.h>
#include "physics/fields/fields_state.h"
#include "shared_structures.h"
#include "core/substances/substances_data.h"
#include "core/domain_grid_rect.h"
#include "data_set/structures/workspace_layout.h"
#include "gcore/d_array.h"

namespace igw { class InfiniteGpuWorld; }
namespace particle_craft::substances { class SubstanceCatalog; }

namespace particle_craft::orchestration
{
	namespace phys_fields = physics_engine::fields;

	// ========================================================================
	// FieldsController — owner-side home of the F11/F12 field module: the
	// kernel tables (built at init, both gravity laws resident, G8), the
	// dense grid buffers over the constant-active rect (G13, bound lazily
	// when the rect first exists and re-bound when it changes), the
	// per-molecule field-acceleration cache, the domain-COM far-tier
	// buffers, and the runtime G scalar (latest-wins via the inbox).
	//
	// Threading: everything runs on the OWNER thread (refresh_runtime at the
	// drive tick boundary, set_gravity_g drained from the inbox register).
	// Dormancy is host-side: G == 0 and no charged substances -> both active
	// flags false in the runtime block -> not a single field kernel launches
	// (F11-R11 / G10, bit-exact).
	// ========================================================================
	class FieldsController {
	public:
		FieldsController(igw::InfiniteGpuWorld* world,
		                 const core::shared::FieldsSettings& fields,
		                 const core::shared::IntermolecularGravitySettings& gravity,
		                 const core::shared::CoulombSettings& coulomb,
		                 const substances::SubstancesData& substances,
		                 const substances::SubstanceCatalog& catalog,
		                 int active_capacity,
		                 bool two_layers,
		                 cudaStream_t sim_stream);
		~FieldsController() = default;

		FieldsController(const FieldsController&) = delete;
		FieldsController& operator=(const FieldsController&) = delete;

		// --- owner thread: runtime scalars (drained from inbox registers) ---
		// 4A step 6: an event — the runtime blocks refresh at the next
		// refresh_runtime() (the drive calls it at the drain end).
		void set_gravity_g(float g) { m_g = g; }
		float gravity_g() const { return m_g; }
		// F11 gravity feature switch (D8): SimAPI_SetGravityG is rejected when
		// the world was initialized with gravity disabled (no section, dead).
		bool gravity_enabled() const { return m_gravity_enabled; }

		// D4b: byte offsets of the workspace sections inside the aux slot-block
		// (0 = feature disabled). The Sim bridge stamps these into the accessor
		// so the field kernels reach gravity(i)/coulomb(i).
		uint32_t gravity_section_offset() const { return m_layout.gravity_off; }
		uint32_t coulomb_section_offset() const { return m_layout.coulomb_off; }

		// Resolved init parameters (for logs / persistence).
		int   gravity_law_p() const { return m_law_p; }
		float gravity_eps_soft() const { return m_eps_soft; }
		int   cells_per_domain() const { return m_cells_per_domain; }

		// --- 4A step 6: event-updated runtime blocks (per layer/plane) ---
		// Stable pointer for the WSM wiring; nullptr for an absent plane.
		// gravity.active/coulomb.active INSIDE the POD are the launch gates
		// (both false = dormant/blocked = zero launches — the old nullptr
		// protocol, folded into the block). Refreshed ONLY by
		// refresh_runtime() — called by the drive at the end of every inbox
		// drain (covers SetGravityG, constant-active edits, load, rebuild).
		const phys_fields::FieldsTickInput* runtime(int layer) const {
			return (layer >= 0 && layer < m_plane_count) ? &m_planes[layer].tick : nullptr;
		}
		void refresh_runtime();

	private:
		bool rebind_rect(const igw::GridRect& rect);
		void refresh_plane_runtime(int layer, bool gravity_on, bool coulomb_on);
		void report_blocked_once(const char* reason);

		igw::InfiniteGpuWorld* m_world;   // non-owning (initializer owns both)
		cudaStream_t m_sim_stream;
		int m_capacity;

		// Feature switches (D8): enabled == 0 -> statically dead for the world.
		bool  m_gravity_enabled = false;
		bool  m_coulomb_enabled = false;

		// Aux slot-block layout (D4b): section offsets + stride, from the enabled
		// flags. Mirrors the layout the initializer used for aux_block_size.
		data_set::WorkspaceLayout m_layout{};

		// Resolved settings (validated at init when the owning feature is on).
		float m_g = 0.0f;                 // runtime G (0 = gravity dormant)
		float m_eps_soft = 0.0f;
		int   m_law_p = 0;
		int   m_cells_per_domain = 0;
		float m_r_pair = 0.0f;

		// Kernel tables (device, built+uploaded at init; both laws resident).
		gcore::d_array<float2> m_gravity_table_p1;
		gcore::d_array<float2> m_gravity_table_p2;
		gcore::d_array<float2> m_coulomb_table;
		// v1.5 energymeter φ (potential) twins — measurement-only consumers
		// (sanctioned exception: same FieldsController memory class as the
		// force tables). φ tables mirror the force tables' residency; the far
		// profile is rebuilt+uploaded on rect rebind (R_ref = rect diagonal).
		gcore::d_array<float> m_gravity_phi_table_p1;
		gcore::d_array<float> m_gravity_phi_table_p2;
		gcore::d_array<float> m_coulomb_phi_table;
		gcore::d_array<float> m_phi_far_profile;
		float m_phi_far_r_ref = 0.0f;
		// Per-type lookups (device, [molecule types]).
		gcore::d_array<float>  m_mass_table;
		gcore::d_array<float>  m_inv_mass_table;
		gcore::d_array<float>  m_inv_moi_table;
		// Charge lookups (F12; empty when the catalog has no charges).
		bool m_has_charges = false;
		gcore::d_array<float2>  m_charge_rel_pos;   // [types x CHARGES_PER_MOLECULE_LIMIT]
		gcore::d_array<__half>  m_charge_q;         // fp16 (the simplified charge format)
		gcore::d_array<uint8_t> m_charge_count;

		// Grid geometry over the bound const-active rect (lazy, re-bound on
		// change). SHARED by both layers — same rect, same K. The per-molecule
		// caches and the charge-site window are NOT grid buffers (D4b): they live
		// in the per-slot aux sections (GravityWorkspace.mol_cache,
		// CoulombWorkspace) reached through the accessor, already per-layer.
		igw::GridRect m_bound_rect = igw::GridRect::empty();
		phys_fields::FieldGridDesc m_grid{};

		// One field plane per layer (D4): the dense ρ/E grids and the quarter-
		// block COM/far tier are PER LAYER — each layer's own mass/charge field.
		// The plane's tick carries the shared geometry + shared table pointers
		// plus this plane's grid buffers.
		struct FieldPlane {
			gcore::d_array<float>  grid_source;    // ρ cells (gravity)
			gcore::d_array<float2> grid_field;     // E cells (gravity)
			gcore::d_array<float>  coulomb_source; // signed charge density cells
			gcore::d_array<float2> coulomb_field;  // E cells (Coulomb)
			gcore::d_array<float4> domain_com;     // far-tier COM [capacity*4]
			gcore::d_array<float2> domain_far;     // far-tier E   [capacity*4]
			// v1.5 energymeter φ grids (sanctioned FieldPlane exception —
			// derivatives of the same G13 geometry; written on measured ticks).
			gcore::d_array<float>  phi_grid;         // gravity φ cells
			gcore::d_array<float>  coulomb_phi_grid; // Coulomb φ_c cells
			gcore::d_array<float>  phi_far;          // far-tier φ at quarter COMs [capacity*4]
			phys_fields::FieldsTickInput tick{};
		};
		static constexpr int MAX_LAYERS = 2;
		FieldPlane m_planes[MAX_LAYERS];
		int  m_plane_count = 1;   // 1 (front only) or 2 (two layers)

		bool m_blocked_reported = false;
	};
}
