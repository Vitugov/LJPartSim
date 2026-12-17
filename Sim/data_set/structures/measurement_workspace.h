#pragma once

#include <cstdint>
#include <cuda_runtime.h>
#include "core/configs/energy_config.h"

// Energymeter per-domain accumulators (docs/energy_meter_design.md §3,
// docs/energy_meter_plan.md C0 п.2): intermediate measurement data lives
// PER-DOMAIN inside the always-present DomainWorkspace — no standalone GPU
// buffers. int64 fixed point, quantum 2^-24 energy units (e_buf sums the
// native 2^-7 e_int quanta losslessly).
//
// The section is pure PER-UPDATE SCRATCH (owner 2026-07-15): every field is
// zeroed and fully rewritten on a measured update — nothing lives across
// updates. Reaction energy is STATE here, not flow: e_chem books the declared
// per-type formation energies (stock chemistry) — no event-time booking by
// foreign kernels exists. Genuine flows (v2 work terms) will ride per-update
// deltas collected at the end of the cycle (the agreed v2 pattern).
namespace particle_craft::data_set {
	struct MeasurementWorkspace {
		long long e_kin_trans;    // Σ ½m·v²            (quantum 2^-24)
		long long e_kin_rot;      // Σ ½I·ω²            (quantum 2^-24)
		long long e_buf;          // Σ e_int            (quantum 2^-7, exact)
		long long e_chem;         // Σ E_form(type)     (quantum 2^-24)
		long long u_ext;          // −Σ m·(g·r)         (quantum 2^-24)
		long long u_lj;           // Σ pairs, ½ a side  (quantum 2^-24)
		long long u_grav;         // v1.5               (quantum 2^-24)
		long long u_coulomb;      // v1.5               (quantum 2^-24)
		uint32_t  mol_count;      // molecules summed (finalize context)
		uint32_t  saturations;    // clipped/saturated contributions this tick
		// v2 flow gate (owner 2026-07-16, «флаг полем, не аргументом»): 1 while
		// a meter session is live — event-site kernels (thermostat rescale)
		// read it through the workspace accessor they already carry and book
		// their work; 0 = zero extra writes, plain bit-exactness. Lives in the
		// SLOT (workspaces never page) — set/cleared over the full capacity by
		// the controller's reset kernel at SetEnergyMeter events; every slot
		// carries the same value.
		uint32_t  flow_on;
		uint32_t  pad_;           // keep the int64 fields 8-aligned
	};

	static_assert(sizeof(MeasurementWorkspace) == 8 * 8 + 16,
		"MeasurementWorkspace layout drifted — the meter kernels index it as a POD");
	static_assert(alignof(MeasurementWorkspace) == 8,
		"int64 accumulators need 8-byte alignment inside the aux slot block");

	// ------------------------------------------------------------------------
	// The v2 ledger door (plan §E.5, the agreed flow pattern): an event-site
	// kernel books its energy flow with ONE call — the contribution is
	// quantized to the 2⁻²⁴ meter grid BEFORE the integer atomic, so the
	// accumulated sum is order-free (the D2 rule). The slot is a cumulative
	// int64 living in the structure that survives everything (the Domain);
	// unsigned atomicAdd of two's-complement words sums signed values exactly.
	// ------------------------------------------------------------------------
	__device__ __forceinline__ void meter_book_flow(
		long long* slot, const float de_units)
	{
		if (de_units == 0.0f) return;
		atomicAdd(reinterpret_cast<unsigned long long*>(slot),
			static_cast<unsigned long long>(__double2ll_rn(
				static_cast<double>(de_units)
				* core::config::energy::METER_INV_QUANTUM)));
	}

	// The EXACT sibling door (Ф′ 2026-07-22, the second named member of the
	// §E.5 family): books a contribution that is ALREADY integer meter quanta
	// (2⁻²⁴) — no float trip, no rounding. Choosing between the two: the
	// float door is the ROUNDING one for physical float flows (work terms);
	// this door is the EXACT one for quantized flows (e_int-quanta payloads,
	// shifted 2⁻⁷ → 2⁻²⁴ by << 17 at the call site) — use it whenever the
	// column must close a balance IDENTICALLY, not approximately.
	__device__ __forceinline__ void meter_book_flow_quanta(
		long long* slot, const long long dq)
	{
		if (dq == 0) return;
		atomicAdd(reinterpret_cast<unsigned long long*>(slot),
			static_cast<unsigned long long>(dq));
	}
}
