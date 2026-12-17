#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include <cstring>

// ============================================================================
// Bond birth-tag hashes (solid authoring S1) — the ONE home for every tag
// minted at molecule birth. Tags are pure functions of birth facts (no
// counters, no epochs — save-friendly by construction); collisions are an
// accepted budget (a phantom springlet that self-heals, bond_links_design).
//
// Three recipes, one per creation path:
//   birth_tag         — worldgen lattice stamp (seed, domain WORLD pos, lattice
//                       index). Moved VERBATIM from bond_lattice_fill_strategy
//                       (bit-exact: pure integer mixing, host/device identical).
//   product_birth_tag — reaction product (bonds × reactions R4): position bits
//                       + domain WORLD pos + the E2 serial ordinal + the
//                       update salt. Stamped by the tail executor.
//   spawn_birth_tag   — runtime content spawn (position bits, domain WORLD pos,
//                       per-domain CPU ordinal, layer). Computed HOST-SIDE by
//                       the content editor (S2 needs tags known before rows are
//                       written) and shipped via the SpawnBuffer plane.
// ============================================================================

namespace particle_craft::physics_engine::bond
{
	__host__ __device__ __forceinline__
	uint32_t float_bits(const float v) {
#ifdef __CUDA_ARCH__
		return __float_as_uint(v);
#else
		uint32_t u;
		std::memcpy(&u, &v, sizeof(u));
		return u;
#endif
	}

	// The D2 birth-hash: mix (seed, domain WORLD position, lattice index).
	// Folding the domain position in is LOAD-BEARING: every domain carries
	// the SAME template lattice — a local-only hash would mint one tag set
	// for the whole world. 0 remaps to 1 (bond_record.h: tag 0 = "no tag").
	__host__ __device__ __forceinline__
	uint32_t birth_tag(const unsigned seed, const int2 dpos, const int idx) {
		uint32_t h = seed;
		h ^= static_cast<uint32_t>(dpos.x) * 0x85ebca6bu;
		h = (h ^ (h >> 13)) * 0xc2b2ae35u;
		h ^= static_cast<uint32_t>(dpos.y) * 0x27d4eb2fu;
		h = (h ^ (h >> 16)) * 0x45d9f3b3u;
		h ^= static_cast<uint32_t>(idx) * 0x9e3779b9u;
		h = (h ^ (h >> 16)) * 0x2c1b3c6du;
		h ^= h >> 13;
		return (h == 0u) ? 1u : h;
	}

	// Reaction-product birth-hash (bonds × reactions R4): (product position
	// bits, domain WORLD position, the E2 serial product ordinal, salt =
	// world_seed ^ update_index). The ordinal is the thread-0 ascending-slot
	// write order of the tail executor — deterministic by construction; the
	// salt keeps two updates' products at the same spot distinct. Same mixing
	// style/finalizer as the recipes below; 0 remaps to 1.
	__host__ __device__ __forceinline__
	uint32_t product_birth_tag(const uint32_t pos_bits_x, const uint32_t pos_bits_y,
	                           const int2 dpos, const int ordinal, const uint32_t salt) {
		uint32_t h = 0x27d4eb2fu ^ (salt * 0x9e3779b9u);
		h ^= pos_bits_x;
		h = (h ^ (h >> 13)) * 0xc2b2ae35u;
		h ^= pos_bits_y;
		h = (h ^ (h >> 16)) * 0x45d9f3b3u;
		h ^= static_cast<uint32_t>(dpos.x) * 0x85ebca6bu;
		h = (h ^ (h >> 13)) * 0x2c1b3c6du;
		h ^= static_cast<uint32_t>(dpos.y) * 0x27d4eb2fu;
		h = (h ^ (h >> 16)) * 0x85ebca6bu;
		h ^= static_cast<uint32_t>(ordinal) * 0xc2b2ae35u;
		h ^= h >> 13;
		h *= 0x45d9f3b3u;
		h ^= h >> 16;
		return (h == 0u) ? 1u : h;
	}

	// Runtime-spawn birth-hash: (birth position bits, domain WORLD position,
	// per-domain CPU ordinal of the batch, layer). Same mixing style/finalizer
	// as birth_tag; the layer keeps front/back twins distinct (mech spawns).
	// Identical batches spawned twice mint identical tags — the accepted
	// collision budget, not an error.
	__host__ __device__ __forceinline__
	uint32_t spawn_birth_tag(const uint32_t pos_bits_x, const uint32_t pos_bits_y,
	                         const int2 dpos, const int ordinal, const int layer) {
		uint32_t h = 0x9e3779b9u ^ (static_cast<uint32_t>(layer) * 0x85ebca6bu);
		h ^= pos_bits_x;
		h = (h ^ (h >> 13)) * 0xc2b2ae35u;
		h ^= pos_bits_y;
		h = (h ^ (h >> 16)) * 0x45d9f3b3u;
		h ^= static_cast<uint32_t>(dpos.x) * 0x27d4eb2fu;
		h = (h ^ (h >> 13)) * 0x2c1b3c6du;
		h ^= static_cast<uint32_t>(dpos.y) * 0x9e3779b9u;
		h = (h ^ (h >> 16)) * 0x85ebca6bu;
		h ^= static_cast<uint32_t>(ordinal) * 0xc2b2ae35u;
		h ^= h >> 13;
		h *= 0x45d9f3b3u;
		h ^= h >> 16;
		return (h == 0u) ? 1u : h;
	}
}
