#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "core/configs/lj_config.h"
#include "core/configs/molecules_config.h"
#include "core/configs/reactions_config.h"
#include "data_set/structures/spatial_grid.h"
#include "data_set/primitives/mol_ref.h"

namespace particle_craft::physics_engine::collisions
{
	// ========================================================================
	// Collision pipeline v2 — shared note/verdict formats + the dist²
	// quantizer (docs/collision_pipeline_plan.md §4/§4a/§5).
	//
	// NOTE (one per OWN molecule, collision_notes[slot], written by the AREA
	// owners via atomicMin):
	//     (dist²_q16 << 16) | ref16
	// ref16 = mol_ref(dir(M→N), slot N).raw() — the mol_ref packing (direction
	// in the LOW nibble, 12-bit slot above it); dir(M→N) is re-based into the
	// coordinate frame of M's OWNER (the note's reader). Empty note = the
	// 0xFFFFFFFF sentinel: a real ref16 never aliases it (dir <= 8 < 0xF), and
	// under min-semantics any real write beats the sentinel. Tie-break rides
	// the low bits — equal quantized distances resolve by (slot, dir), bit-
	// stable for any writer set (min is commutative AND idempotent).
	//
	// VERDICT (one per OWN molecule, collision_verdict[slot], written by the
	// decision kernel; consumed by the tail executor from plan step 2 on).
	// Slot-array, NOT a compact list: parallel writers + a compact list would
	// be an arrival-order compaction (the D1-forbidden class). Layout:
	//     (kind << 24) | (rule_id << 16) | ref16
	// kind = FUSION (ref16 = partner as in the note) or FISSION (ref16 =
	// 0xFFFF, no partner). No verdict = 0xFFFFFFFF (kind 0xFF is not real).
	// Fusion-first guarantees <= 1 event per molecule, so one word suffices.
	// ========================================================================

	inline constexpr uint32_t NOTE_NONE = 0xFFFFFFFFu;
	inline constexpr uint32_t VERDICT_NONE = 0xFFFFFFFFu;

	inline constexpr uint32_t VERDICT_KIND_FUSION = 0x01u;
	inline constexpr uint32_t VERDICT_KIND_FISSION = 0x02u;
	// E4: a fission fired by the THERMAL channel (buffers on) — same event
	// physics, but the executor deducts E_diss from the parent's buffer
	// (the sufficiency guard at the decision makes the deduction covered).
	// The stochastic rate_per_step channel keeps the plain FISSION kind and
	// pays nothing in both modes (its energetics ride the rule ΔE).
	inline constexpr uint32_t VERDICT_KIND_FISSION_THERMAL = 0x03u;
	inline constexpr uint16_t VERDICT_NO_PARTNER = 0xFFFFu;
	// Inheritance canon (part B, bond_inheritance_plan.md — supersedes the
	// hash placer canon of plan §5): rides the top bit of the kind byte on
	// FUSION verdicts — set iff THIS side INHERITS (mutates in place into
	// product_a; keeps slot, tag, bonds, position). The role is decided by
	// the RULE (my type == rule.reagent_a), same-type pairs tie-break via
	// first_is_placer (the strict total order — complementary answers).
	// 2→1: the inheritor side also executes the event (pool, deposit) and
	// its E2b pays the dying side's rupture debt; 2→2: BOTH sides execute
	// their own node, the flag only assigns product_a vs product_b.
	inline constexpr uint32_t VERDICT_INHERIT_FLAG = 0x80000000u;

	// The note's ref16 is a mol_ref: 12-bit slot index must cover the domain
	// molecule limit (plan §4) and the direction nibble must stay below the
	// sentinel's 0xF for the non-aliasing argument to hold.
	static_assert(core::config::molecules::PER_DOMAIN_LIMIT <= 4095,
		"note ref16 packs a 12-bit molecule slot (collision plan §4)");
	static_assert(igw::directions::COUNT <= 9,
		"note sentinel non-aliasing needs direction <= 8 < 0xF");

	// ---- dist² quantization (Q16 over PAIR_DIST_SQ_MAX) ----
	// Scale reserve: a future consumer measures SEPARATING pairs after a full
	// update of drift — hence (CHUNK + GUARD)², not (cut+skin)² (owner,
	// 2026-07-09). Quantum ~0.003 Å² — physically indistinguishable.
	inline constexpr float PAIR_DIST_SQ_MAX =
		(core::operations::Dom::CHUNK_WIDTH + core::config::lj::GUARD)
		* (core::operations::Dom::CHUNK_WIDTH + core::config::lj::GUARD);
	inline constexpr float PAIR_DIST_Q16_SCALE = 65536.0f / PAIR_DIST_SQ_MAX;

	// BasePairList partners are within cut+skin at build time and the positions do
	// not move between the build and the pairing scan — the quantizer never
	// saturates inside the collision pass itself.
	static_assert(core::config::lj::MAX_DISTANCE * core::config::lj::MAX_DISTANCE
		<= PAIR_DIST_SQ_MAX,
		"pairing distances must fit the quantizer range without saturation");

	// Floor quantization is monotone -> min over the packed word == min over
	// the distance; SATURATING (beyond max -> 0xFFFF = "farthest", order
	// preserved). constexpr: the host quantizes catalog radii ONCE at load
	// with this same function — integer compares in the decision are then
	// bit-agreed on both sides for free (plan §4a step 4).
	__host__ __device__ constexpr uint16_t quantize_dist_sq(const float dist_sq) {
		const float scaled = dist_sq * PAIR_DIST_Q16_SCALE;
		return (scaled >= 65535.0f) ? static_cast<uint16_t>(0xFFFFu)
		                            : static_cast<uint16_t>(scaled);
	}

	// Fission impact-channel contact radius, quantized at compile time
	// (R5: one constexpr for the whole simulation, not per-rule).
	inline constexpr uint16_t CONTACT_RADIUS_Q16 =
		quantize_dist_sq(core::config::reactions::REACTION_CONTACT_RADIUS_SQ);

	// ---- packers / accessors ----

	__host__ __device__ constexpr uint32_t make_note(const uint16_t dist_q16,
		const uint16_t ref16)
	{
		return (static_cast<uint32_t>(dist_q16) << 16) | ref16;
	}

	__host__ __device__ constexpr uint16_t note_dist_q16(const uint32_t note) {
		return static_cast<uint16_t>(note >> 16);
	}

	__host__ __device__ constexpr uint16_t note_ref16(const uint32_t note) {
		return static_cast<uint16_t>(note & 0xFFFFu);
	}

	__host__ __device__ constexpr uint32_t make_fusion_verdict(
		const uint16_t partner_ref16, const uint8_t rule_id)
	{
		return (VERDICT_KIND_FUSION << 24)
			| (static_cast<uint32_t>(rule_id) << 16) | partner_ref16;
	}

	__host__ __device__ constexpr uint32_t make_fission_verdict(const uint8_t rule_id) {
		return (VERDICT_KIND_FISSION << 24)
			| (static_cast<uint32_t>(rule_id) << 16) | VERDICT_NO_PARTNER;
	}

	__host__ __device__ constexpr uint32_t make_thermal_fission_verdict(const uint8_t rule_id) {
		return (VERDICT_KIND_FISSION_THERMAL << 24)
			| (static_cast<uint32_t>(rule_id) << 16) | VERDICT_NO_PARTNER;
	}

	__host__ __device__ constexpr uint32_t verdict_kind(const uint32_t verdict) {
		return (verdict >> 24) & 0x7Fu;   // placer flag masked off
	}

	__host__ __device__ constexpr bool verdict_inherits(const uint32_t verdict) {
		return (verdict & VERDICT_INHERIT_FLAG) != 0u;
	}

	__host__ __device__ constexpr uint8_t verdict_rule(const uint32_t verdict) {
		return static_cast<uint8_t>((verdict >> 16) & 0xFFu);
	}

	__host__ __device__ constexpr uint16_t verdict_ref16(const uint32_t verdict) {
		return static_cast<uint16_t>(verdict & 0xFFFFu);
	}
}
