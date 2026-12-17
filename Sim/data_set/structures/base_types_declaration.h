#pragma once


#include "data_set/structures/data_set_aliases.h"
#include "data_set/structures/bounds_ops.h"
#include <cuda_fp16.h>
#include "data_set/primitives/fixed_point.h"
#include "data_set/primitives/vec2.h"
#include "data_set/primitives/range.h"
#include "data_set/primitives/scalar.h"
#include "data_set/primitives/half.h"
#include "data_set/primitives/exp_index_counter.h"
#include "data_set/primitives/mol_ref.h"
#include "data_set/primitives/mol_type.h"
#include "data_set/primitives/mol_lj_ref_temp.h"
#include "data_set/primitives/angleU16.h"
#include "data_set/primitives/pack_4.h"
#include "data_set/primitives/chunk.h"
#include "data_set/structures/partition_layout.h"
#include "data_set/primitives/pairlist_partners_6.h"

namespace particle_craft::data_set
{
	// ============================================================================
	// Derived constants (used by type definitions below)
	// ============================================================================

	static constexpr float REL_DISTANCE_MAX  = molecules_config::RADIUS_LIMIT * base_config::SQRT2_F;
	static constexpr float SIGMA_HALF_MIN    = base_config::SIGMA_MIN / 2;
	static constexpr float SIGMA_HALF_MAX    = lj_config::SIGMA_MAX / 2;

	// ============================================================================
	// LJ position bounds (for lj_pos_t quantization range)
	// ============================================================================

	// Bounds of the largest LJ interaction window
	using LJWindowBounds = core::operations::MakeBoundsOps<core::config::spatial::WinGridConfigH1>;

	// Max molecule migration between LJ position recalculations
	static constexpr float LJ_POS_MARGIN = physics_config::MAX_TRANSLATION_PER_STEP
	                                      * base_config::NARROW_PHASE_ITERATIONS;

	static constexpr float LJ_POS_LEFT   = LJWindowBounds::LEFT   - LJ_POS_MARGIN;
	static constexpr float LJ_POS_RIGHT  = LJWindowBounds::RIGHT  + LJ_POS_MARGIN;
	static constexpr float LJ_POS_BOTTOM = LJWindowBounds::BOTTOM - LJ_POS_MARGIN;
	static constexpr float LJ_POS_TOP    = LJWindowBounds::TOP    + LJ_POS_MARGIN;

	// ============================================================================
	// Positional types
	// ============================================================================

	using lj_pos_t = primitives::AsymVec2<
		LJ_POS_LEFT,   LJ_POS_RIGHT,
		LJ_POS_BOTTOM, LJ_POS_TOP,
		int16_t>;

	// Visualization position — same quantized encoding as lj_pos_t, so an atom snapshot
	// gather is a direct copy (molecules quantize into it). Defined separately to make the
	// dependency explicit; the assert fires if the encodings ever diverge (then the atom
	// gather would need a conversion instead of a copy).
	using vis_pos_t = primitives::AsymVec2<
		LJ_POS_LEFT,   LJ_POS_RIGHT,
		LJ_POS_BOTTOM, LJ_POS_TOP,
		int16_t>;
	static_assert(std::is_same_v<vis_pos_t, lj_pos_t>,
		"vis_pos_t must match lj_pos_t for zero-conversion atom gather");

	using mol_pos_t = float2;

	using rel_pos_t = primitives::SymVec2<
		-molecules_config::RADIUS_LIMIT,
		 molecules_config::RADIUS_LIMIT,
		 int16_t>;

	using max_rel_dist_t = primitives::ScalarFP<-REL_DISTANCE_MAX, REL_DISTANCE_MAX, int16_t>;

	// ============================================================================
	// Motion types
	// ============================================================================

	using vel_t = float2;

	//acc_t — removed, acceleration split into separate float arrays (acceleration_x, acceleration_y)

	// ============================================================================
	// Particle parameter types
	// ============================================================================

	using sigma_half_t = primitives::ScalarFP<SIGMA_HALF_MIN, SIGMA_HALF_MAX, int8_t>;

	using lambda_t = primitives::ExpIndexCounter<33, 1, 1, primitives::CountingMode::Q16>;

	using eps_24_sqrt_t = __half;

	using mass_t = __half;

	using mass_inv_t = __half;

	// The per-SITE atom-type byte of the LJ window: an index into the window's
	// LJ PALETTE (TypePalette::LJ_SLOTS = 256), NOT the catalog id — decode
	// through palette.lj_global[] (type_palette.h).
	using lj_type_t = std::uint8_t;

	// ============================================================================
	// Angular types
	// ============================================================================

	// Full-precision ω (owner decision 2026-07-16): the half re-store each
	// narrow iteration was the dominant rotor NVE noise source; float + the
	// AngleU32 orientation together collapse rotor drift to the single-site
	// floor (see project_rotor_heating / the energymeter melt probe).
	using ang_vel_t = primitives::Scalar<primitives::FloatPolicy>;

	// Fixed-point acceleration accumulator (determinism D2): the per-molecule
	// acceleration_x/y and angular_acceleration arrays accumulate int32 fixed
	// point — integer atomicAdd is associative, so the sum does not depend on
	// the contribution order. Scales + rationale: physics_config.h
	// (ACCEL_FIXED_*); encode/decode: physics/helpers/acceleration_helpers.cuh.
	using accel_accum_t = int32_t;

	// Tracked-molecule PAIR id: 0 = not tracked (the overwhelming default);
	// != 0 = pair id into the tracked table (physics/tracking/) — both twins
	// of a mech body carry the SAME id, the layer picks the entry array.
	// The alias is used EVERYWHERE so the width can be swapped later.
	using tracked_id_t = uint16_t;

	// Passive per-molecule energy buffer: data and its movement only for now
	// (no kernel reads or writes semantics into it); the energy physics is a
	// future package and the type is expected to change with it.
	using e_int_t = uint32_t;

	// PHASE COORDINATE of the melt window (schema Б′, 2026-07-25): the position
	// of a molecule's buffer inside [T_lo, T_hi], SATURATING at both ends —
	// LIQ_FULL means "at or above T_hi". The force weight is DERIVED from it
	// (liq = min(p/((1−BAND)·LIQ_FULL), 1)); gates read the phase, forces read
	// the weight. The alias is used EVERYWHERE so the width can be swapped.
	//
	// WIDTH IS LOAD-BEARING, not a style choice: u8 fails twice. (1) The latch
	// step is sub-byte by construction — Δliq = q/(c·ΔT + L) is ~0.26 byte per
	// update on a 1000-update transit, so it rounds to zero and the thermometer
	// deadlocks. (2) An 8-bit APPLIED weight re-introduces ringing at the
	// quantization floor: one tick of 1/255 books S_i/255, which equals St
	// steps of the phase — for St > 1 the step overshoots and chatters. Hence
	// the applied weight may not be coarser than the step the buffer capacity
	// allows. fp16 is worse than u16 here: its resolution is coarsest near 1.0,
	// exactly where the transcription band lives.
	using liq_t = uint16_t;
	static constexpr liq_t LIQ_FULL = 65535;   // saturation = at/above T_hi

	// Fixed-point u32 angle (owner decision 2026-07-16): exact wrap via
	// integer overflow, ±half-step (~7e-10 rad) accumulation error — the u16
	// predecessor's coarse steps and sub-half-step rotation stall scale away.
	using orient_t = primitives::AngleU32;

	// ============================================================================
	// Reference types
	// ============================================================================

	using mol_lj_ref = mol_lj_ref_temp<uint8_t>;
	using lj_pairlist_info = mol_lj_ref_temp<sigma_half_t>;

	// The per-molecule type word: 15-bit index + REACTION_BLOCKED flag
	// (bit A). Strong type — consumers pick .index() or .raw() explicitly.
	using MolType = primitives::MolType;

	// The molecule-type byte of the packed LJ scatter ref: the window's
	// PALETTE slot (TypePalette::MOL_SLOTS = 255, 0xFF = PAL_NONE), NOT the
	// catalog id — decode through palette.mol_global[]. Distinct from the
	// 16-bit persistent type word above (ref => palette, Domain => global).
	using mol_type_t = uint8_t;
	// Site -> molecule scatter target: mol_ref + lj_rank + mol_type packed into the
	// mol_lj_ref_temp additional-data slot (mirrors lj_pairlist_info). Used as the
	// dom_spatial -> molecule reverse map consumed by the fused LJ force kernel.
	using mol_scatter_ref = mol_lj_ref_temp<mol_type_t>;

	// ============================================================================
	// Size constants (for IDE tooltip inspection)
	// ============================================================================

	namespace details
	{
		constexpr int lj_pos_t_size = sizeof(lj_pos_t);
		constexpr int mol_pos_t_size = sizeof(mol_pos_t);
		constexpr int rel_pos_t_size = sizeof(rel_pos_t);
		constexpr int max_rel_dist_t_size = sizeof(max_rel_dist_t);
		constexpr int vel_t_size = sizeof(vel_t);
		constexpr int sigma_half_t_size = sizeof(sigma_half_t);
		constexpr int lambda_t_size = sizeof(lambda_t);
		constexpr int eps_24_sqrt_t_size = sizeof(eps_24_sqrt_t);
		constexpr int mass_t_size = sizeof(mass_t);
		constexpr int mass_inv_t_size = sizeof(mass_inv_t);
		constexpr int lj_type_t_size = sizeof(lj_type_t);
		constexpr int ang_vel_t_size = sizeof(ang_vel_t);
		constexpr int accel_accum_t_size = sizeof(accel_accum_t);
		constexpr int orient_t_size = sizeof(orient_t);
	}
}
