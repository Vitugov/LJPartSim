#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "core/log/gpu_log_desc.cuh"
#include "data_set/structures/base_types_declaration.h"

// ============================================================================
// The liq₈ lazy-birth-rule tripwire (Ф′3, owner 2026-07-22).
//
// The persistent liq₈ byte has NO unborn state (raw scheme, P3): birth is
// detected in the bake by «e_int == 0 ⇔ the birth ledger» — every creation
// path starts buffers at zero, so the anchor initializes honestly and never
// books. A molecule BORN with e_int > 0 breaks that detection: the bake would
// read a stale/zero anchor and mint a phantom melt credit (0 → f(e), unearned
// |fade|·Δliq injection) on its first front pass.
//
// Today a hot birth is impossible BY CONSTRUCTION: content spawns and worldgen
// fillers write e_int = 0 literally. This guard exists for the day that
// construction is lifted (spawn-with-temperature): it fires the LOUD
// BOND_BIRTH_HOT marker instead of letting the ledger silently mint energy.
// Spec §7.3: adding spawn-with-temperature MUST revisit the lazy rule — this
// tripwire is the enforcement, not the revision.
//
// Two awakening paths have been LIFTED and RESOLVED (their call sites are
// gone — each got the §7.3 revision instead of the tripwire):
//   О9 (bonds × mech, 2026-07-28): the T2 tunnel commit is a TRANSFER, not a
//   birth — the molecule's liq anchor and tag ride along with its e_int and
//   the lazy rule is never consulted.
//   В7 (bonds × reactions, 2026-07-28): a reaction PRODUCT is a legal hot
//   birth — the tail executor writes the computed anchor liq := f(e_deposit)
//   at the deposit (bond_liq_anchor.cuh, the same f as the bake — no phantom
//   melt credit exists to guard against). BOND_BIRTH_SITE_PRODUCT left the
//   site enum with it.
//
// Call sites (the remaining awakening path):
//   1. spawn_molecules_kernel        (content spawn — spawn-with-temperature)
// ============================================================================

namespace particle_craft::physics_engine::bond
{
	// Site tags for the marker's d payload (which awakening path fired).
	enum BondBirthSite : uint32_t {
		BOND_BIRTH_SITE_SPAWN   = 1,
		// 2 was PRODUCT (В7 lift: the anchor write is the revision, not a
		// violation), 3 was TUNNEL (О9 lift: a jump is a transfer) — both
		// retired, values not reused (log decoding stays unambiguous).
	};

	// bond_off = DomainAccessor.m_bond_off of the layer the molecule is born
	// INTO (0 ⇔ bonds disabled for the world — the guard is free then).
	__device__ __forceinline__ void bond_birth_guard(
		const core::log::GpuLogBufferDesc& gpu_log,
		const uint32_t bond_off,
		const int domain_idx, const int slot,
		const data_set::e_int_t e_raw, const BondBirthSite site)
	{
		if (bond_off == 0u || e_raw == 0u) return;
		gpu_log.push_fields(core::log::BOND_BIRTH_HOT,
			gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
			static_cast<uint32_t>(slot),
			static_cast<uint32_t>(e_raw),
			static_cast<uint32_t>(site));
	}
}
