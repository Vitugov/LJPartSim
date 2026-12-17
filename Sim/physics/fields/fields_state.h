#pragma once

#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include "core/configs/fields_config.h"
#include "core/configs/molecules_config.h"
#include "core/configs/validation_config.h"
#include "data_set/structures/base_types_declaration.h"
#include "data_set/structures/coulomb_workspace.h"

// ============================================================================
// Field module (F11 self-gravity / F12 Coulomb) — plain state PODs shared
// between the host side (FieldsController tick assembly) and the field
// kernels. Mirrors the F5 tools_state.h pattern: everything a prep/apply
// launch needs for one update, assembled on the owner thread.
//
// The grid is a dense cell array over the CONSTANT-ACTIVE bounding rect
// (G13); domains outside the rect contribute nothing and sample nothing
// (documented scenario-contract boundary). Cell addressing is domain-
// relative (int domain offsets vs the rect origin + local float position),
// so world-scale coordinates never enter float math.
// ============================================================================

namespace particle_craft::physics_engine::fields
{
	// Per-molecule cache stride: one slot per possible molecule of a domain.
	static constexpr int CACHE_STRIDE = core::config::molecules::PER_DOMAIN_LIMIT;

	// Grid geometry over the const-active rect. POD, passed by value.
	struct FieldGridDesc {
		int2  origin{};             // rect min corner (domain grid coords)
		int2  size{};               // rect size in domains
		int   cells_per_domain = 0; // K (init parameter, G3)
		int   cells_x = 0;          // size.x * K
		int   cells_y = 0;          // size.y * K
		float cell_size = 0.0f;     // domain width / K
		float inv_cell_size = 0.0f;

		__host__ __device__ __forceinline__
		bool contains_domain(const int2 dom) const {
			return dom.x >= origin.x && dom.x < origin.x + size.x
			    && dom.y >= origin.y && dom.y < origin.y + size.y;
		}

		// Row-major tile index of a domain inside the rect (caller checks contains).
		__host__ __device__ __forceinline__
		int tile_index(const int2 dom) const {
			return (dom.y - origin.y) * size.x + (dom.x - origin.x);
		}

		__host__ __device__ __forceinline__
		int total_cells() const { return cells_x * cells_y; }

		// Continuous cell coordinate of a LOCAL position inside domain `dom`
		// (cell centers sit at integer+0.5 coordinates).
		__device__ __forceinline__
		float2 cell_coord(const int2 dom, const float2 local_pos) const {
			return make_float2(
				(dom.x - origin.x) * static_cast<float>(cells_per_domain) + local_pos.x * inv_cell_size,
				(dom.y - origin.y) * static_cast<float>(cells_per_domain) + local_pos.y * inv_cell_size);
		}
	};

	// Gravity consumer input (grid tier + domain-COM far tier).
	struct GravityTickInput {
		bool  active = false;
		float g = 0.0f;             // runtime scalar, multiplies at APPLY time (§3.2)
		const float2* kernel_table = nullptr;   // [(2K+1)²] per-unit-mass (Ex,Ey), law+softening+taper baked
		float*  grid_source = nullptr;          // ρ cells [cells_x * cells_y]
		float2* grid_field  = nullptr;          // E cells [cells_x * cells_y]
		// per-molecule accel cache is the GravityWorkspace section (accessor, D4b)
		float4* domain_com  = nullptr;          // [active capacity] (Σm, Σm·wx, Σm·wy, unused)
		float2* domain_far  = nullptr;          // [active capacity] far-tier E at domain COM
		const float* mass_table = nullptr;      // [molecule types] molecule mass
		int   law_p = core::config::fields::GRAVITY_LAW_P_DEFAULT;
		float eps_soft = core::config::fields::GRAVITY_EPS_SOFT_DEFAULT;

		// --- v1.5 energymeter φ (potential) tier — measurement-only consumers,
		// stamped alongside the force pointers (same FieldsController memory
		// class; the force path never reads these). ---
		const float* phi_table = nullptr;       // [(2K+1)²] scalar φ twin of kernel_table
		float*       phi_grid  = nullptr;       // φ cells [cells_x * cells_y]
		float*       phi_far   = nullptr;       // far-tier φ at quarter COMs [capacity*4]
		const float* phi_far_profile = nullptr; // radial φ_far [PHI_FAR_PROFILE_SAMPLES]
		float phi_far_r_ref = 0.0f;             // profile reference radius (rect diagonal)
		float phi_far_inv_step = 0.0f;          // (samples−1) / r_ref
	};

	// ------------------------------------------------------------------------
	// Coulomb consumer (F12 Tier 2). Charge-site instances live in a
	// fields-owned per-active-slot workspace: an H1 (8×8-chunk) window of
	// sites bucketed by SITE position (mirroring LjSpDataH1 — a site of an
	// own molecule protruding past the domain edge is a force TARGET in the
	// neighbor's domain list and scatters back through its mol_lj_ref), the
	// own-domain target list, and the ChargePairList list (G4: candidates =
	// own chunk + 8, radius r_pair + skin, rebuilt every update).
	// ------------------------------------------------------------------------

	// ChargeWorkspace moved to data_set as CoulombWorkspace (D4/D5) —
	// data_set/structures/coulomb_workspace.h.

	struct CoulombTickInput {
		bool  active = false;
		float r_pair = core::config::fields::COULOMB_R_PAIR_DEFAULT;
		const float2* kernel_table = nullptr;   // coulomb grid table (switch + taper baked)
		float*  grid_source = nullptr;          // signed charge density cells
		float2* grid_field  = nullptr;          // E cells
		// The charge-site window + grid caches are the CoulombWorkspace section
		// (accessor, D4b) — no raw pointers here.
		// Per-type charge lookups (host-built at init from the catalog).
		const float2*  charge_rel_pos = nullptr;   // [types * CHARGES_PER_MOLECULE_LIMIT]
		const __half*  charge_q = nullptr;         //   ... (fp16 — the simplified charge format)
		const uint8_t* charge_count = nullptr;     // [types]
		const float*   inv_mass = nullptr;         // [types]
		const float*   inv_moi = nullptr;          // [types]; 0 = rotation disabled

		// --- v1.5 energymeter φ tier (measurement-only; no far tier — the
		// Coulomb grid is screened by design beyond one domain). ---
		const float* phi_table = nullptr;   // scalar φ_c twin (switch complement + taper + cap baked)
		float*       phi_grid  = nullptr;   // φ_c cells [cells_x * cells_y]
	};

	// Everything the fields prep launches need for one update; the SAME POD
	// is consumed by the narrow-loop apply launches (the cache pointers and
	// the runtime scalars are what apply needs).
	struct FieldsTickInput {
		FieldGridDesc grid;
		GravityTickInput gravity;
		CoulombTickInput coulomb;
	};
}
