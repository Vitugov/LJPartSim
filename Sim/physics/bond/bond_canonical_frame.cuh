#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include <cstring>
#include "core/configs/domains_config.h"

namespace particle_craft::physics_engine::bond {

	// ========================================================================
	// Canonical-frame pair geometry (dynamics plan §B2; execution Q&A В2,
	// owner pick (б)). The rupture verdict is BINARY — the two halves of a
	// bond are pruned by DIFFERENT kernels (each site's area owner), so the
	// r² they compare against 4σ² must be BIT-IDENTICAL on both sides. The
	// window positions are NOT (pos + 75.0f rounds before the lj_pos_t
	// quantization — per-frame deltas differ by a quant at the threshold);
	// the HOME bits of both molecules ARE the shared truth.
	//
	// Recipe: order the endpoints by the canonical key (bond_tag, ord,
	// home-domain offset) — both evaluators agree on the order; evaluate
	// both SITE positions from home bits (the lj_site_geometry float order:
	// rotate, then translate); shift the HIGHER endpoint into the LOWER
	// endpoint's home frame by 75·Δdom (Δdom = difference of the two
	// direction vectors — frame-invariant: both evaluators see the same
	// integer difference regardless of which domain they run in); subtract,
	// square. Identical inputs + identical expression trees → identical
	// bits → symmetric verdicts, halves die synchronously without
	// communication.
	//
	// __host__ __device__: the B4 CPU gate replicates the EXACT formula
	// from LMOL home bits (single-site scenes degenerate to positions only:
	// rel_pos = (0,0) rotates and adds exactly to zero).
	// ========================================================================

	struct BondEndpoint {
		float2 pos;        // home-local molecule position (raw home bits)
		float2 cos_sin;    // home orientation cos/sin
		float2 rel_pos;    // site relative position (type lookup)
		int    dom_x;      // home-domain offset in domain units — any common
		int    dom_y;      //   origin (both evaluators use their own; only
		                   //   the DIFFERENCE enters the math)
		uint32_t tag;      // bond_tag (the canonical key's major component)
		uint8_t  ord;      // site ordinal
	};

	// The lj_site_geometry float order (rotate, then translate) — kept
	// verbatim so a future unification cannot silently reorder the ops.
	__host__ __device__ __forceinline__
	float2 bond_site_position(const BondEndpoint& e)
	{
		const float rx = e.rel_pos.x * e.cos_sin.x - e.rel_pos.y * e.cos_sin.y;
		const float ry = e.rel_pos.x * e.cos_sin.y + e.rel_pos.y * e.cos_sin.x;
		return make_float2(e.pos.x + rx, e.pos.y + ry);
	}

	__host__ __device__ __forceinline__
	bool bond_endpoint_less(const BondEndpoint& a, const BondEndpoint& b)
	{
		if (a.tag != b.tag) return a.tag < b.tag;
		if (a.ord != b.ord) return a.ord < b.ord;
		// Pathological full tag+ord collision: fall back to the home-domain
		// offset difference (a real pair never has both equal AND the same
		// home domain — that would be one site).
		if (a.dom_x != b.dom_x) return a.dom_x < b.dom_x;
		return a.dom_y < b.dom_y;
	}

	// ------------------------------------------------------------------------
	// The thermal-rupture draw hash (variant Г P2, spec §6.2.2): a pure
	// symmetric function of the RAW HOME position bits of both MOLECULES +
	// the ord of both ends — bytes, not arithmetic (the reaction-identity
	// precedent): no site positions are computed, so a cross-frame divergence
	// is impossible by construction. Canonical endpoint order via
	// bond_endpoint_less makes the fold symmetric; the same hash is (1) the
	// pre-sample draw, (2) the refined-rate draw (ЖРЕБИЙ ОДИН, Д4) and
	// (3) the matching key in the fused kill branch. Persistent through
	// save/load for free (positions are state; no update counter).
	// Clamped to ≤ 0xFFFFFFFE so the note sentinel can never be matched.
	// Named property (О8(б)): a pair with STRICTLY unchanged bits re-draws
	// the same lottery every update — only v ≡ 0 matter (frozen skin,
	// mech pins), where ruptures are not wanted anyway.
	// ------------------------------------------------------------------------
	__host__ __device__ __forceinline__
	uint32_t bond_float_bits(const float v)
	{
#ifdef __CUDA_ARCH__
		return __float_as_uint(v);
#else
		uint32_t u;
		static_assert(sizeof(u) == sizeof(v), "float bits");
		std::memcpy(&u, &v, sizeof(u));
		return u;
#endif
	}

// (bond_thermal_hash — the symmetric position-bit draw lottery of the
// thermal-rupture channel — died with the channel: schema B-prime, the
// geometric 2-sigma cut is deterministic and draws nothing.
// bond_float_bits above stays: it is the shared bit-exactness helper.)

	__host__ __device__ __forceinline__
	float bond_pair_r2(const BondEndpoint& a, const BondEndpoint& b)
	{
		const bool a_first = bond_endpoint_less(a, b);
		const BondEndpoint& lo = a_first ? a : b;
		const BondEndpoint& hi = a_first ? b : a;

		const float2 lo_site = bond_site_position(lo);
		float2 hi_site = bond_site_position(hi);
		// 75·Δdom: small-integer multiples of an exactly representable
		// float — the shift itself is exact; the ADD rounds, but in the
		// same expression tree on both sides.
		hi_site.x += core::config::domains::WIDTH_F  * static_cast<float>(hi.dom_x - lo.dom_x);
		hi_site.y += core::config::domains::HEIGHT_F * static_cast<float>(hi.dom_y - lo.dom_y);

		const float dx = hi_site.x - lo_site.x;
		const float dy = hi_site.y - lo_site.y;
		return dx * dx + dy * dy;
	}
}
