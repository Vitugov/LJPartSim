#pragma once

#include <cstdint>
#include <type_traits>
#include <cuda_runtime.h>


namespace particle_craft::data_set::primitives
{
	// ========================================================================
	// MolType — the per-molecule 16-bit type word, reinterpreted as
	//   bits 0..14 : type index into the per-type lookup tables (32k types)
	//   bit  15    : REACTION_BLOCKED ("bit A") — the molecule is excluded
	//                from reactions while set. A standalone capability flag,
	//                not derived from anything; ownership rule: one bit — one
	//                writer domain (currently mech::RegistryRefresh, tracked
	//                molecules only). The λ lifecycle never touches it.
	//
	// Strong type: NO implicit conversion to integer. Consumers choose
	// explicitly between
	//   .index() — table lookups, identity hashes, visuals (bit A must not
	//              leak into any of those), interop seams;
	//   .raw()   — bitwise persistence and the canonical sort rank (the full
	//              word, flag included).
	// See docs/tracked_molecules_design.md §2.1.
	// ========================================================================
	class MolType
	{
		uint16_t m_value;

		__host__ __device__ __forceinline__
		explicit constexpr MolType(const uint16_t raw) : m_value(raw) {}

	public:
		static constexpr uint16_t INDEX_MASK           = 0x7FFF;
		static constexpr uint16_t REACTION_BLOCKED_BIT = 0x8000;

		// Trivial: lives in POD SoA arrays (Domain::molecules), value
		// uninitialized exactly like the raw uint16_t it replaces.
		MolType() = default;

		__host__ __device__ __forceinline__
		static constexpr MolType from_index(const uint16_t index) {
			return MolType(static_cast<uint16_t>(index & INDEX_MASK));
		}

		__host__ __device__ __forceinline__
		constexpr uint16_t index() const { return static_cast<uint16_t>(m_value & INDEX_MASK); }

		__host__ __device__ __forceinline__
		constexpr bool reaction_blocked() const { return (m_value & REACTION_BLOCKED_BIT) != 0; }

		__host__ __device__ __forceinline__
		void set_reaction_blocked(const bool blocked) {
			m_value = blocked ? static_cast<uint16_t>(m_value | REACTION_BLOCKED_BIT)
			                  : static_cast<uint16_t>(m_value & INDEX_MASK);
		}

		__host__ __device__ __forceinline__
		constexpr uint16_t raw() const { return m_value; }
	};

	// Bitwise-persisted (LMOL dumps, world saves) and reinterpret-cast in the
	// spawn wire buffer — those seams never see a compile error, so the layout
	// is pinned here instead.
	static_assert(sizeof(MolType) == 2, "MolType must stay 2 bytes: LMOL/save formats and spawn-buffer casts depend on it");
	static_assert(std::is_trivially_copyable_v<MolType>, "MolType must stay trivially copyable (device SoA copies are bitwise)");
}
