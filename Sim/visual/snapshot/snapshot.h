#pragma once

#include <cstdint>
#include <cmath>
#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include "data_set/structures/base_types_declaration.h"   // data_set::vis_pos_t, data_set::VIS_PER_DOMAIN_LIMIT
#include "core/common/global_position.h"          // core::common::GlobalPosition


// ============================================================================
//  Snapshot — the owner -> render data channel (lifted out of domain memory).
//
//  The simulation/owner side GATHERS per-domain particle data into a Snapshot;
//  the render side reads it (never live domains). Layout decisions (see
//  docs/decouple_sim_render_design.md):
//   - Per-domain fixed slots (DomainVisualSnapshot) mirror data_set::LjVisualData,
//     so the gather kernel reuses the existing per-domain populate shape and the
//     data fill needs no prefixes (prefixes are a separate pass).
//   - Positions are stored quantized (vis_pos_t = lj_pos_t encoding): atoms copy
//     directly, molecules quantize at gather. The render-fill decodes + applies
//     the camera transform (camera-independent snapshot -> camera-hybrid at render).
//   - One unified buffer per mode (mode-interpreted type_id); the display mode is
//     snapshot-authoritative and reaches the shader via a separate meta buffer.
//   - Two render layers (back/front) are carried as layer[layer_count] (runtime).
// ============================================================================

namespace particle_craft::visual
{
	using data_set::vis_pos_t;
	// Snapshot per-domain capacity, unified over both display modes (molecules
	// vs atoms): one snapshot buffer serves either mode, so it is sized to the
	// larger of the two per-domain limits.
	static constexpr int VIS_PER_DOMAIN_LIMIT =
		(core::config::molecules::PER_DOMAIN_LIMIT > core::config::lj::PER_DOMAIN_LIMIT)
		? core::config::molecules::PER_DOMAIN_LIMIT : core::config::lj::PER_DOMAIN_LIMIT;
	using core::common::GlobalPosition;

	// Max display layers per slot (back + front). Runtime layer_count <= MAX_LAYERS.
	static constexpr int MAX_LAYERS = 2;

	// Viewed region as a flat POD (device-usable lowering of GridRect).
	// Mapping inside the rectangle is bijective: slot = (y - y0) * w + (x - x0).
	struct RectPod {
		int x0;   // origin x (world domain grid)
		int y0;   // origin y (world domain grid)
		int w;    // width  in domains
		int h;    // height in domains
	};

	// Per-domain visual block — same shape as data_set::LjVisualData, unified for both
	// display modes (type_id is mode-interpreted). Fixed per-domain slots.
	struct DomainVisualSnapshot {
		vis_pos_t local_pos[VIS_PER_DOMAIN_LIMIT];   // 4B; atoms: copy, molecules: quantize
		uint32_t  type_id  [VIS_PER_DOMAIN_LIMIT];   // mode-interpreted (molecule_type_id | lj_type)
		// velocity-color (later, additive): float speed[VIS_PER_DOMAIN_LIMIT];
	};

	// The bond `packed` word (docs/render_buffers.md §2, docs/bond_render_plan.md §9):
	//   bits 0–3   multiplicity − 1 (Molecules mode: m parallel lines for m
	//              bonds between one molecule pair, m clamped to 16; 0 = a single line)
	//   bits 4–7   this line's index i in its group (0..m−1, clamped to 15)
	//   bits 8–14  reserved (0)
	//   bit 15     the layer (the Unity fill ORs it; 0 in the snapshot)
	//   bits 16–31 strain u ∈ [0, 1] (unorm16): one LINEAR scale over the
	//              bonded SITES' distance, u = (r/σ_AB − 0.3) / (2.5 − 0.3);
	//              0 = pressed to the 0.3σ tech floor, 1 = the 2.5σ cut (the
	//              bond is about to vanish), rest r_e = 2^(1/6)σ -> u ≈ 0.374.
	namespace bond_packing
	{
		static constexpr float STRAIN_R_MIN = 0.3f;   // in σ_AB: the LJ/bond tech floor
		static constexpr float STRAIN_R_MAX = 2.5f;   // in σ_AB: the bond cut (the only reaper)
		static constexpr int   MULTIPLICITY_MAX = 16;

		__host__ __device__ __forceinline__ uint32_t strain_bits(const float r_over_sigma) {
			float u = (r_over_sigma - STRAIN_R_MIN) / (STRAIN_R_MAX - STRAIN_R_MIN);
			u = fminf(fmaxf(u, 0.0f), 1.0f);
			return static_cast<uint32_t>(u * 65535.0f + 0.5f) << 16;
		}

		// m = bonds in the molecule pair (>= 1), i = this line's index (0..m−1).
		__host__ __device__ __forceinline__ uint32_t class_bits(const int m, const int i) {
			if (m <= 1) return 0u;
			const int me = (m > MULTIPLICITY_MAX ? MULTIPLICITY_MAX : m) - 1;
			const int ie = (i > 15) ? 15 : (i < 0 ? 0 : i);
			return static_cast<uint32_t>(me) | (static_cast<uint32_t>(ie) << 4);
		}
	}

	// One bond segment of the snapshot (docs/bond_render_plan.md §3.1), 12 B:
	// `a` = the emitting end (own site / own molecule COM — always inside the
	// emitting domain's window range, so vis_pos_t holds it), `d` = b − a as
	// half2 (a partner COM in a neighbour domain may leave the vis_pos_t range;
	// the short delta never does). `packed` = the bond_packing word above with
	// bit 15 clear (the fill ORs the layer flag).
	struct BondVisualSegment {
		vis_pos_t a;
		__half2   d;
		uint32_t  packed;
	};

	// One layer's bond segments: a FLAT array (not per-domain fixed slots —
	// a fully bonded domain × the viewed capacity would cost hundreds of MB),
	// addressed per viewed slot by count/prefix exactly like the particles.
	struct SnapshotBondLayer {
		int*               count;      // device [Vn_cap] per viewed-slot segment count
		int*               prefix;     // device [Vn_cap] base offset in `segments`
		int*               total;      // device [1]      layer segment total (unclamped)
		// The multiplicity vote (docs/bond_multiplicity_perf_problem.md, the
		// split EMIT): 1 iff the slot emits a bond with a multi-site end in
		// Molecules mode — written by COUNT (block vote), routes the slot to
		// the light or the full EMIT launch. Pre-zeroed per publish.
		int*               multi;      // device [Vn_cap]
		BondVisualSegment* segments;   // device [capacity]
	};

	// One display layer; owns its device arrays (allocated by SnapshotBuffer, sized to
	// the viewed capacity Vn_cap = max rectangle area).
	struct SnapshotLayer {
		int*                  count;    // device [Vn_cap]  per viewed-slot particle count
		int*                  prefix;   // device [Vn_cap]  base offset in the output buffer (separate pass)
		DomainVisualSnapshot* domains;  // device [Vn_cap]  per-domain blocks
		int*                  total;    // device [1]       layer instance subtotal (prefix output)
	};

	// Host-authored scalar header; passed BY VALUE to kernels (the launch is the implicit H2D).
	struct SnapshotMeta {
		int            mode;                 // visual::DisplayModeId
		int            layer_count;          // 1..MAX_LAYERS (runtime topology)
		RectPod        viewed_rect;          // slot <-> world-position arithmetic
		int            viewed_count;         // = viewed_rect.w * viewed_rect.h
		int            total[MAX_LAYERS];    // HOST mirror of each layer's total (D2H), for the count API
		int            bond_total[MAX_LAYERS]; // HOST mirror of each layer's bond total (D2H; 0 = no bonds)
		int            bond_capacity;        // segments per layer (0 = no bond snapshot)
		GlobalPosition set_camera;           // applicability stamp (D-step camera hybrid)
		int            render_margin;        // display ring radius in domains (D-step)
		float          z_offset[MAX_LAYERS]; // per-layer depth (-2 back / 0 front)
	};

	// One snapshot = one buffer entry. Owns its device arrays (lifetime managed by SnapshotBuffer).
	// Two cross-stream events bridge the async gather (producer/sim stream) and fill
	// (consumer/render stream):
	//   ready_event — producer records after the gather; consumer waits before the fill
	//                 (slot data is ready on the GPU).      [producer -> consumer]
	//   free_event  — consumer records after the fill; producer waits before re-gathering
	//                 into this slot (slot no longer read).  [consumer -> producer]
	struct Snapshot {
		SnapshotMeta  meta;                // host (pinned); kernels receive it by value
		SnapshotLayer layer[MAX_LAYERS];   // device per-layer bundles (use layer_count)
		SnapshotBondLayer bonds[MAX_LAYERS]; // device per-layer bond segments (null when meta.bond_capacity == 0)
		cudaEvent_t   ready_event;         // filled  (producer -> consumer)
		cudaEvent_t   free_event;          // consumed (consumer -> producer)
		// L14 count contract: recorded by the producer after the layer-total D2Hs;
		// publish() cudaEventQuery-s it before trusting meta.total[] of the
		// PREVIOUS publish (with bounded in-flight the host can run ahead of the
		// GPU by more than one publish — "previous" is not a landing guarantee).
		cudaEvent_t   count_event;
	};
}
