#include "orchestration/controllers/fields_controller.h"
#include "physics/fields/field_kernel_table.h"
#include "core/substances/substance_catalog.h"
#include "core/configs/validation_config.h"
#include "infinite_gpu_world.h"
#include "orchestration/api/api_error_state.h"
#include "gcore/cuda_error_check.h"
#include "gcore/log_macro.h"
#include <vector>
#include <cmath>
#include <stdexcept>
#include <string>

namespace particle_craft::orchestration
{
	namespace cfg = core::config::fields;

	FieldsController::FieldsController(igw::InfiniteGpuWorld* world,
	                                   const core::shared::FieldsSettings& fields,
	                                   const core::shared::IntermolecularGravitySettings& gravity,
	                                   const core::shared::CoulombSettings& coulomb,
	                                   const substances::SubstancesData& substances,
	                                   const substances::SubstanceCatalog& catalog,
	                                   int active_capacity,
	                                   bool two_layers,
	                                   cudaStream_t sim_stream)
		: m_world(world)
		, m_sim_stream(sim_stream)
		, m_capacity(active_capacity)
	{
		// D4: one field plane per layer (back allocated ONLY when two_layers AND
		// the owning feature is enabled — the zero-runtime-allocation invariant
		// holds; a one-layer world keeps a single plane).
		m_plane_count = two_layers ? 2 : 1;

		// D8: explicit feature switches. A disabled feature is statically dead —
		// no tables, no section (step 4b), and its numeric knobs are NOT read.
		m_gravity_enabled = (gravity.enabled != 0);
		m_coulomb_enabled = (coulomb.enabled != 0);
		// D4b: section offsets/stride of the aux slot-block — must match the
		// aux_block_size the initializer passed to add_world (same enabled flags).
		m_layout = data_set::compute_workspace_layout(m_gravity_enabled, m_coulomb_enabled);

		// Shared grid geometry K: required as soon as any field feature is on.
		// Even only — the paired-column convolution processes two x-adjacent
		// cells per thread. Out of range = a rejected init (sticky error).
		if (m_gravity_enabled || m_coulomb_enabled) {
			const int k = fields.cellsPerDomainAxis;
			if (k < cfg::CELLS_PER_DOMAIN_MIN || k > cfg::CELLS_PER_DOMAIN_MAX || (k % 2) != 0) {
				throw std::runtime_error("FieldsController: cellsPerDomainAxis must be even in ["
					+ std::to_string(cfg::CELLS_PER_DOMAIN_MIN) + ", "
					+ std::to_string(cfg::CELLS_PER_DOMAIN_MAX) + "]");
			}
			m_cells_per_domain = k;
		}

		// Gravity knobs — validated only when enabled (initialG 0 is legal: a
		// world whose G slider starts at zero).
		if (m_gravity_enabled) {
			if (!std::isfinite(gravity.initialG) || gravity.initialG < 0.0f) {
				throw std::runtime_error("FieldsController: intermolecularGravity.initialG must be finite and >= 0");
			}
			if (!std::isfinite(gravity.epsSoft) || !(gravity.epsSoft > 0.0f)) {
				throw std::runtime_error("FieldsController: intermolecularGravity.epsSoft must be finite and > 0");
			}
			if (gravity.lawP != 1 && gravity.lawP != 2) {
				throw std::runtime_error("FieldsController: intermolecularGravity.lawP must be 1 or 2");
			}
			m_g = gravity.initialG;
			m_eps_soft = gravity.epsSoft;
			m_law_p = gravity.lawP;
		}

		// Coulomb knobs.
		if (m_coulomb_enabled) {
			if (!(coulomb.rPair > 0.0f) || coulomb.rPair > cfg::COULOMB_R_PAIR_MAX) {
				throw std::runtime_error("FieldsController: coulomb.rPair must be in (0, "
					+ std::to_string(cfg::COULOMB_R_PAIR_MAX) + "]");
			}
			m_r_pair = coulomb.rPair;
		}

		// Kernel tables: both gravity laws built + uploaded once (G8; selected
		// per tick by m_law_p, the G slider never rebuilds anything). Built only
		// when gravity is enabled — a disabled feature carries no table.
		if (m_gravity_enabled) {
			const auto t1 = phys_fields::build_gravity_kernel_table(
				m_cells_per_domain, 1, m_eps_soft);
			const auto t2 = phys_fields::build_gravity_kernel_table(
				m_cells_per_domain, 2, m_eps_soft);
			m_gravity_table_p1.allocate(t1.size());
			m_gravity_table_p2.allocate(t2.size());
			CHECK_CUDA_ERROR(cudaMemcpy(m_gravity_table_p1.data(), t1.data(),
				t1.size() * sizeof(float2), cudaMemcpyHostToDevice));
			CHECK_CUDA_ERROR(cudaMemcpy(m_gravity_table_p2.data(), t2.data(),
				t2.size() * sizeof(float2), cudaMemcpyHostToDevice));

			// v1.5 energymeter: φ twins (same residency as the force tables) +
			// the far-tier radial profile slot (contents built on rect rebind —
			// R_ref is the rect diagonal, unknown at init).
			const auto p1 = phys_fields::build_gravity_phi_table(
				m_cells_per_domain, 1, m_eps_soft);
			const auto p2 = phys_fields::build_gravity_phi_table(
				m_cells_per_domain, 2, m_eps_soft);
			m_gravity_phi_table_p1.allocate(p1.size());
			m_gravity_phi_table_p2.allocate(p2.size());
			CHECK_CUDA_ERROR(cudaMemcpy(m_gravity_phi_table_p1.data(), p1.data(),
				p1.size() * sizeof(float), cudaMemcpyHostToDevice));
			CHECK_CUDA_ERROR(cudaMemcpy(m_gravity_phi_table_p2.data(), p2.data(),
				p2.size() * sizeof(float), cudaMemcpyHostToDevice));
			m_phi_far_profile.allocate(cfg::PHI_FAR_PROFILE_SAMPLES);
		}

		// Per-type tables (gravity sources = molecule masses at COM; the
		// Coulomb consumers need inverse mass / inverse MoI host copies too).
		// Only needed when a field feature is on.
		if (m_gravity_enabled || m_coulomb_enabled) {
			const int types = substances.molecule_types_count;
			std::vector<float> masses(types), inv_mass(types), inv_moi(types);
			for (int i = 0; i < types; ++i) {
				const float mass = substances.molecule_types[i].mass;
				const float moi = substances.molecule_types[i].momentOfInertia;
				masses[i] = mass;
				inv_mass[i] = (mass > 0.0f) ? 1.0f / mass : 0.0f;
				inv_moi[i] = (moi > 0.0f) ? 1.0f / moi : 0.0f;   // 0 = rotation disabled
			}
			m_mass_table.allocate(types);
			m_inv_mass_table.allocate(types);
			m_inv_moi_table.allocate(types);
			CHECK_CUDA_ERROR(cudaMemcpy(m_mass_table.data(), masses.data(),
				types * sizeof(float), cudaMemcpyHostToDevice));
			CHECK_CUDA_ERROR(cudaMemcpy(m_inv_mass_table.data(), inv_mass.data(),
				types * sizeof(float), cudaMemcpyHostToDevice));
			CHECK_CUDA_ERROR(cudaMemcpy(m_inv_moi_table.data(), inv_moi.data(),
				types * sizeof(float), cudaMemcpyHostToDevice));
		}

		// F12 charge lookups from the schema-v2 defs. Coulomb activity =
		// m_coulomb_enabled && the catalog carries charges (D8: the old "charges
		// alone switch Coulomb on" rule is gone — it is a world setting now).
		m_has_charges = catalog.has_charged_molecules();
		if (m_coulomb_enabled && m_has_charges) {
			constexpr int SLOTS = core::config::validation::CHARGES_PER_MOLECULE_LIMIT;
			const auto& defs = catalog.get_molecule_defs();
			const int types = substances.molecule_types_count;
			std::vector<float2>  rel(static_cast<size_t>(types) * SLOTS, make_float2(0.0f, 0.0f));
			// fp16 charges (the simplified format): |q| <= CHARGE_LIMIT = 10
			// with fractional partial charges — half holds them at ~3 decimal
			// digits; the pair product of two halves is exact in fp32.
			std::vector<__half>  q(static_cast<size_t>(types) * SLOTS, __float2half(0.0f));
			std::vector<uint8_t> count(types, 0);
			for (int t = 0; t < types && t < static_cast<int>(defs.size()); ++t) {
				const auto& charges = defs[t].charges;
				const int n = static_cast<int>(std::min<size_t>(charges.size(), SLOTS));
				count[t] = static_cast<uint8_t>(n);
				for (int r = 0; r < n; ++r) {
					rel[static_cast<size_t>(t) * SLOTS + r] =
						make_float2(charges[r].x, charges[r].y);
					q[static_cast<size_t>(t) * SLOTS + r] = __float2half(charges[r].q);
				}
			}
			m_charge_rel_pos.allocate(rel.size());
			m_charge_q.allocate(q.size());
			m_charge_count.allocate(count.size());
			CHECK_CUDA_ERROR(cudaMemcpy(m_charge_rel_pos.data(), rel.data(),
				rel.size() * sizeof(float2), cudaMemcpyHostToDevice));
			CHECK_CUDA_ERROR(cudaMemcpy(m_charge_q.data(), q.data(),
				q.size() * sizeof(__half), cudaMemcpyHostToDevice));
			CHECK_CUDA_ERROR(cudaMemcpy(m_charge_count.data(), count.data(),
				count.size() * sizeof(uint8_t), cudaMemcpyHostToDevice));

			const auto ct = phys_fields::build_coulomb_kernel_table(
				m_cells_per_domain, m_r_pair);
			m_coulomb_table.allocate(ct.size());
			CHECK_CUDA_ERROR(cudaMemcpy(m_coulomb_table.data(), ct.data(),
				ct.size() * sizeof(float2), cudaMemcpyHostToDevice));

			// v1.5 energymeter: the φ_c twin (switch complement + taper + cap
			// baked by the same split functions — U' == −F along the seam).
			const auto cpt = phys_fields::build_coulomb_phi_table(
				m_cells_per_domain, m_r_pair);
			m_coulomb_phi_table.allocate(cpt.size());
			CHECK_CUDA_ERROR(cudaMemcpy(m_coulomb_phi_table.data(), cpt.data(),
				cpt.size() * sizeof(float), cudaMemcpyHostToDevice));
		}

		// Per-layer plane buffers (D4): quarter-block far tier (4 blocks/slot,
		// gravity-only) + dense ρ/E grids (preallocated ONCE at the MAX footprint
		// so no allocation ever happens on the sim path — the grid is dense over
		// the const-active bounding rect, budget-capped at m_capacity domains, so
		// cells <= capacity * K²; rebind_rect only recomputes geometry). The back
		// plane exists only when m_plane_count == 2.
		const size_t max_cells = static_cast<size_t>(m_capacity)
			* static_cast<size_t>(m_cells_per_domain) * m_cells_per_domain;
		for (int L = 0; L < m_plane_count; ++L) {
			FieldPlane& plane = m_planes[L];
			if (m_gravity_enabled) {
				plane.domain_com.allocate(static_cast<size_t>(m_capacity) * 4);
				plane.domain_far.allocate(static_cast<size_t>(m_capacity) * 4);
				plane.grid_source.allocate(max_cells);
				plane.grid_field.allocate(max_cells);
				plane.phi_grid.allocate(max_cells);
				plane.phi_far.allocate(static_cast<size_t>(m_capacity) * 4);
			}
			if (m_coulomb_enabled && m_has_charges) {
				plane.coulomb_source.allocate(max_cells);
				plane.coulomb_field.allocate(max_cells);
				plane.coulomb_phi_grid.allocate(max_cells);
			}
		}

		LOG_MESSAGE("FieldsController: init (G={}, p={}, epsSoft={}, cells/domain={}, rPair={}, layers={})",
			m_g, m_law_p, m_eps_soft, m_cells_per_domain, m_r_pair, m_plane_count);
	}

	void FieldsController::report_blocked_once(const char* reason)
	{
		if (m_blocked_reported) return;
		m_blocked_reported = true;
		LOG_ERROR("FieldsController: field feature is enabled but blocked: {}", reason);
		core::ApiErrorState::instance().set(-1,
			(std::string("field module blocked: ") + reason).c_str());
	}

	bool FieldsController::rebind_rect(const igw::GridRect& rect)
	{
		// Budget guard: the grid is dense over the BOUNDING rect of the
		// constant-active set — an L-shaped zone inflates the bbox. Cap the
		// bbox at the active capacity (the reference scene is ~10³ domains).
		const long long rect_domains =
			static_cast<long long>(rect.width()) * rect.height();
		if (rect_domains > m_capacity) {
			report_blocked_once("constant-active bounding rect exceeds the active capacity");
			return false;
		}

		const int cells_x = rect.width() * m_cells_per_domain;
		const int cells_y = rect.height() * m_cells_per_domain;
		const size_t cells = static_cast<size_t>(cells_x) * cells_y;

		// D7: grids are preallocated at capacity × K² in the ctor — rebind only
		// recomputes geometry. cells <= the preallocated max by the budget guard.

		m_bound_rect = rect;
		m_blocked_reported = false;

		// Shared geometry (both layers use the same rect + K); copied into each
		// plane's runtime block in refresh_runtime.
		phys_fields::FieldGridDesc& grid = m_grid;
		grid.origin = rect.minCorner;
		grid.size = make_int2(rect.width(), rect.height());
		grid.cells_per_domain = m_cells_per_domain;
		grid.cells_x = cells_x;
		grid.cells_y = cells_y;
		grid.cell_size = core::config::domains::WIDTH_F / m_cells_per_domain;
		grid.inv_cell_size = 1.0f / grid.cell_size;

		// v1.5 energymeter: rebuild the far-tier φ profile against the new
		// R_ref = rect diagonal (the explicit finite reference — the p=1 log
		// potential has no infinity to reference; a constant offset is gate-
		// irrelevant, and no in-rect pair can exceed the diagonal). Rebind is
		// an event (owner thread, drain boundary), not a per-update cost.
		if (m_gravity_enabled) {
			const double diag_x = static_cast<double>(rect.width())
				* core::config::domains::WIDTH;
			const double diag_y = static_cast<double>(rect.height())
				* core::config::domains::HEIGHT;
			m_phi_far_r_ref = static_cast<float>(
				std::sqrt(diag_x * diag_x + diag_y * diag_y));
			const auto profile = phys_fields::build_gravity_phi_far_profile(
				m_law_p, m_eps_soft, m_phi_far_r_ref, cfg::PHI_FAR_PROFILE_SAMPLES);
			CHECK_CUDA_ERROR(cudaMemcpy(m_phi_far_profile.data(), profile.data(),
				profile.size() * sizeof(float), cudaMemcpyHostToDevice));
		}

		LOG_MESSAGE("FieldsController: grid bound to rect [{}..{}]x[{}..{}] ({} cells)",
			rect.x_min(), rect.x_max(), rect.y_min(), rect.y_max(), cells);
		return true;
	}

	void FieldsController::refresh_runtime()
	{
		// 4A step 6: the runtime blocks are re-assembled ONLY here — the
		// drive calls this at the end of every inbox drain (covers
		// SetGravityG, constant-active edits, load, rebuild); the update
		// itself never consults the controller. Both actives false = the
		// old nullptr protocol (dormant/blocked = zero launches).
		const bool gravity_on = m_gravity_enabled && (m_g != 0.0f);
		const bool coulomb_on = m_coulomb_enabled && m_has_charges;
		auto deactivate_all = [&] {
			for (int L = 0; L < m_plane_count; ++L) {
				m_planes[L].tick.gravity.active = false;
				m_planes[L].tick.coulomb.active = false;
			}
		};
		if (!gravity_on && !coulomb_on) {
			deactivate_all();   // fully dormant (F11-R11 / G10)
			return;
		}

		// The grid is defined over the constant-active bounding rect (G13):
		// enabling a field feature without a zone is a reported error and the
		// module stays dormant until one appears. Geometry is SHARED by the
		// planes.
		const igw::GridRect rect = m_world->constant_active_bounds(0);
		if (rect.is_empty()) {
			report_blocked_once("no constant-active zone (SimAPI_SetDomainsConstantActive first)");
			deactivate_all();
			return;
		}
		if (!(rect == m_bound_rect)) {
			if (!rebind_rect(rect)) { deactivate_all(); return; }
		}

		for (int layer = 0; layer < m_plane_count; ++layer)
			refresh_plane_runtime(layer, gravity_on, coulomb_on);
	}

	void FieldsController::refresh_plane_runtime(int layer, bool gravity_on, bool coulomb_on)
	{
		FieldPlane& plane = m_planes[layer];
		plane.tick.grid = m_grid;   // shared geometry into this plane's tick

		phys_fields::GravityTickInput& gravity = plane.tick.gravity;
		gravity.active = gravity_on;
		if (gravity_on) {
			gravity.g = m_g;
			gravity.law_p = m_law_p;
			gravity.eps_soft = m_eps_soft;
			gravity.kernel_table = (m_law_p == 1)
				? m_gravity_table_p1.data() : m_gravity_table_p2.data();
			gravity.grid_source = plane.grid_source.data();
			gravity.grid_field = plane.grid_field.data();
			// mol_cache is now the GravityWorkspace section (accessor, D4b).
			gravity.domain_com = plane.domain_com.data();
			gravity.domain_far = plane.domain_far.data();
			gravity.mass_table = m_mass_table.data();
			// v1.5 energymeter φ tier (measurement-only consumers).
			gravity.phi_table = (m_law_p == 1)
				? m_gravity_phi_table_p1.data() : m_gravity_phi_table_p2.data();
			gravity.phi_grid = plane.phi_grid.data();
			gravity.phi_far = plane.phi_far.data();
			gravity.phi_far_profile = m_phi_far_profile.data();
			gravity.phi_far_r_ref = m_phi_far_r_ref;
			gravity.phi_far_inv_step = (m_phi_far_r_ref > 0.0f)
				? (cfg::PHI_FAR_PROFILE_SAMPLES - 1) / m_phi_far_r_ref : 0.0f;
		}

		phys_fields::CoulombTickInput& coulomb = plane.tick.coulomb;
		coulomb.active = coulomb_on;
		if (coulomb_on) {
			// The charge-site window + grid caches are the CoulombWorkspace
			// section now (accessor, D4b) — no controller array to grow.
			coulomb.r_pair = m_r_pair;
			coulomb.kernel_table = m_coulomb_table.data();
			coulomb.grid_source = plane.coulomb_source.data();
			coulomb.grid_field = plane.coulomb_field.data();
			coulomb.charge_rel_pos = m_charge_rel_pos.data();
			coulomb.charge_q = m_charge_q.data();
			coulomb.charge_count = m_charge_count.data();
			coulomb.inv_mass = m_inv_mass_table.data();
			coulomb.inv_moi = m_inv_moi_table.data();
			// v1.5 energymeter φ tier.
			coulomb.phi_table = m_coulomb_phi_table.data();
			coulomb.phi_grid = plane.coulomb_phi_grid.data();
		}
	}
}
