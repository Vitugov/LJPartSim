#pragma once

#include <cstdint>
#include "core/log/gpu_log_entry.h"

// ============================================================================
// Energymeter (docs/energy_meter_design.md, plan docs/energy_meter_plan.md) —
// host-gated per-domain energy accounting observer. Plain state POD shared
// between the owner side (EnergymeterController / inbox) and the WSM launch
// site, F5 tools_state.h pattern.
//
// Delivery = a SECOND SESSION on the gpu_log rails (design decision 18): the
// finalize kernel pushes one W-record per layer per measured update into the
// meter's own GpuLogEntry channel buffer; the controller's file sink
// reassembles the entries into text lines. The record protocol below IS the
// channel contract — the SimTests decoder mirrors it.
// ============================================================================

namespace particle_craft::physics_engine::measurement
{
	// ------------------------------------------------------------------------
	// W-record value order (schema 1). Every value travels as ONE int64 in the
	// channel (two u32 halves per push slot; float context = bit_cast to u32,
	// zero-extended) and as ONE decimal integer column in the file. `update`
	// and `layer` are NOT here — they ride the entry tick and the entry code.
	// v2 source slots are present with zeros from day one (design §3.2).
	// ------------------------------------------------------------------------
	enum WValue : int {
		W_SYS_FLAGS = 0,   // fingerprint bit field (WFlag below)
		W_STRIDE,          // measure every N-th update
		W_LAYERS,          // layer bitmask: 1 = front, 2 = back, 3 = both
		W_BETA,            // exchange β        (f32 bits)
		W_G,               // self-gravity G    (f32 bits)
		W_GX,              // directed gravity  (f32 bits)
		W_GY,              //                   (f32 bits)
		W_N_MOLECULES,     // device-summed over the aggregated domains
		W_N_DOMAINS,       // domains aggregated (the active count)
		W_ZONE_X0,         // const-active bounding rect (domain grid coords)
		W_ZONE_Y0,
		W_ZONE_X1,
		W_ZONE_Y1,
		W_E_KIN_TRANS,     // stock columns (§3.1), meter quanta
		W_E_KIN_ROT,
		W_E_BUF,           // native 2^-7 quanta (exact)
		W_E_CHEM,          // Σ E_form(type) — stock chemistry (owner 2026-07-15)
		W_U_EXT,
		W_U_LJ,
		W_U_GRAV,
		W_U_COULOMB,
		W_N_EVENTS,        // v2 slot (event counting returns with the v2 flows)
		W_SATURATIONS,
		W_W_THERMOSTAT,    // v2 slots — zeros until instrumented
		W_W_FORCEHAND,
		W_W_MECH,
		W_DE_TUNNEL,
		W_U_FADE_SHORTFALL,// Ф′: Σ Д10 unpaid freeze debits (bond worlds) —
		                   // an INJECTION source (de_sources side, sign +),
		                   // exact integer path (schema 2)
		W_VALUE_COUNT      // = 28
	};

	// Two int64 values per channel entry (4 u32 payload words).
	static constexpr int W_VALUES_PER_ENTRY = 2;
	static constexpr int W_ENTRIES_PER_RECORD =
		(W_VALUE_COUNT + W_VALUES_PER_ENTRY - 1) / W_VALUES_PER_ENTRY;   // 14 (28/2)

	// Entry code: base | (layer << 8) | part. The meter channel never mixes
	// with the diagnostics session, so the code space is private to it.
	static constexpr uint32_t W_CODE_BASE = 0x454D0000u;   // "EM"
	__host__ __device__ __forceinline__
	uint32_t w_code(const int layer, const int part) {
		return W_CODE_BASE | (static_cast<uint32_t>(layer) << 8)
		     | static_cast<uint32_t>(part);
	}
	__host__ __device__ __forceinline__ bool w_code_valid(const uint32_t code) {
		return (code & 0xFFFF0000u) == W_CODE_BASE;
	}
	__host__ __device__ __forceinline__ int w_code_layer(const uint32_t code) {
		return static_cast<int>((code >> 8) & 0xFFu);
	}
	__host__ __device__ __forceinline__ int w_code_part(const uint32_t code) {
		return static_cast<int>(code & 0xFFu);
	}

	// sys_flags bits — the config fingerprint (design §2.4): without it the
	// file consumer cannot tell a leak from an uninstrumented v1/v2 source.
	enum WFlag : uint32_t {
		WFLAG_THERMOSTAT   = 1u << 0,   // F5 window active on this layer
		WFLAG_FORCEHAND    = 1u << 1,
		WFLAG_GRAVITY      = 1u << 2,   // F11 field active on this layer
		WFLAG_COULOMB      = 1u << 3,   // F12 field active on this layer
		WFLAG_REACTIONS    = 1u << 4,
		WFLAG_ENERGY_E1    = 1u << 5,   // reactions in E1 (ledgered) mode
		WFLAG_EXCHANGE     = 1u << 6,   // E2 exchange present
		WFLAG_MECH         = 1u << 7,   // mech content live (two-layer)
		WFLAG_OPEN_BOUNDARY= 1u << 8,
		// The λ-ramp latch (lambda_state::ramp_possible): immature molecules
		// MAY exist — the intro-λ ramp is a designed NON-CONSERVATIVE
		// mechanism (the potential deepens under a maturing molecule with no
		// book entry; measured: a pair well pumps exactly its depth), so a
		// record carrying this bit may drift for that reason alone. NVE gates
		// require it clear over the gated window.
		WFLAG_LAMBDA_RAMP  = 1u << 9,
	};

	// ------------------------------------------------------------------------
	// EnergymeterTickInput — the controller-owned runtime block (SystemsWiring
	// points at it; mutated ONLY at event points on the owner thread). The
	// channel pointers are stable once the session exists; the launch gate is
	// the drive-owned UpdateActivity.energymeter[layer] bits, never this POD.
	// ------------------------------------------------------------------------
	struct EnergymeterTickInput {
		// Meter channel (second gpu_log session) device pointers.
		core::log::GpuLogEntry* channel_entries = nullptr;
		uint32_t* channel_tail = nullptr;
		uint32_t* channel_dropped = nullptr;
		uint32_t  channel_capacity = 0;
		// Fingerprint context (event-mirrored from the inbox registers /
		// const-active bounds; β and G ride the WSM wiring / fields POD).
		int   stride = 0;
		int   layers_mask = 0;        // bit L = layer L selected
		float gx = 0.0f;              // directed gravity (F6 register mirror)
		float gy = 0.0f;
		int   zone_x0 = 0;            // const-active bounding rect
		int   zone_y0 = 0;
		int   zone_x1 = 0;
		int   zone_y1 = 0;
	};

	// Host-composed context half of a finalize launch (values 0..12; the
	// kernel overwrites W_N_MOLECULES with the device sum and appends the
	// aggregated stock/flow columns).
	struct MeterFinalizeContext {
		long long values[W_VALUE_COUNT];
	};
}
