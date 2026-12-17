#pragma once

#include <cuda_runtime.h>
#include "physics/mech/mech_state.h"
#include "core/configs/mech_config.h"
#include "physics/physics_aliases.h"
#include "data_set/structures/domain.h"
#include "data_set/structures/domain_accessor.cuh"
#include "data_set/structures/bond_catalog.h"
#include "core/log/gpu_log_desc.cuh"
#include "gcore/cuda_error_check.h"

namespace particle_craft::physics_engine::mech
{
	// ========================================================================
	// T2 CommitJumps (M7) — after the narrow loop (positions FINAL): one
	// thread owns one domain-pair index and commits BOTH directions of that
	// index serially, in ascending src-slot order per layer — in-process
	// bit-determinism holds even at the capacity ceiling (no atomics on the
	// receiver pool; the thread is that pool's only writer here).
	//
	// A jump is the FULL slot copy (position as-is, velocities, orientation,
	// angular velocity, type, λ — the whole molecule) into the tail of the
	// SAME domain index of the OTHER layer; the src slot goes to the layer's
	// tunnel-removal buffer, consumed by the SAME update's trailing prep (T3).
	// Receiver overflow cancels the jump (backpressure — the molecule stays,
	// the front+back sum is invariant) with a loud TUNNEL_JUMP_CAP.
	//
	// A winner whose FINAL position drifted out of its domain is skipped
	// (owner-approved revision): the trailing transfer will move it across
	// the domain border — committing it too would duplicate the molecule.
	// It re-draws next update from its new domain.
	// ========================================================================

	__global__ void mech_tunnel_commit_kernel(
		const MechTickInput in,
		const data_set::DomainAccessor front,
		const data_set::DomainAccessor back,
		const int domains_count,
		const core::log::GpuLogBufferDesc gpu_log)
	{
		const int d = blockIdx.x * blockDim.x + threadIdx.x;
		if (d >= domains_count) return;

		#pragma unroll
		for (int L = 0; L < 2; ++L) {
			const int n = in.jump_counts[L];
			if (n <= 0) continue;
			const data_set::DomainAccessor& src_acc = (L == 0) ? front : back;
			const data_set::DomainAccessor& dst_acc = (L == 0) ? back : front;
			data_set::Domain* src = src_acc.get_domain(d);
			data_set::Domain* dst = dst_acc.get_domain(d);
			if (src == nullptr || dst == nullptr) continue;

			// Serial ascending-slot pass over this domain's proposals.
			int last = -1;
			for (;;) {
				int next = INT_MAX;
				for (int i = 0; i < n; ++i) {
					const int2 p = in.jump_proposals[L][i];
					if (p.x != d) continue;
					if (p.y > last && p.y < next) next = p.y;
				}
				if (next == INT_MAX) break;
				last = next;

				const float2 pos = src->molecules.position[next];
				if (DomOps::Bounds::is_outside(pos)) continue;   // transfer owns it

				const int dst_slot = static_cast<int>(dst->molecules_count);
				if (dst_slot >= DomOps::Cfg::MOLECULES_LIMIT) {
					gpu_log.push_fields(core::log::TUNNEL_JUMP_CAP,
						gpu_log.encode_dom(static_cast<uint32_t>(d)),
						0u, static_cast<uint32_t>(next),
						static_cast<uint32_t>(DomOps::Cfg::MOLECULES_LIMIT));
					continue;
				}
				dst->molecules.copy_from(src->molecules, next, dst_slot);
				dst->molecules_count = static_cast<uint32_t>(dst_slot + 1);

				// BOND PAYLOAD RIDES THE JUMP (the О9 lift, 2026-07-28).
				// A jump is a TRANSFER, not a birth — the molecule carries
				// its own e_int, so its liq ANCHOR must arrive with it: the
				// receiver's tail slot is zero-filled by the row-scatter
				// invariant, and a zero anchor against a hot buffer is
				// exactly what mints a phantom melt credit on the first bake
				// (the Ф′3 BOND_BIRTH_HOT tripwire that used to guard this
				// site — its premise "the tunnel is a birth" is what the lift
				// revised, spec §7.3). The TAG travels too, so dust that
				// tunnelled can re-weld on the other side (§4d workaround).
				// Records need nothing: T1 refuses bonded molecules, so a
				// jumper has none, and the trailing prep rebuilds the row
				// addressing wholesale.
				if (dst_acc.m_bond_off != 0u) {
					const data_set::BondCatalog* src_cat = src_acc.bond_catalog(d);
					data_set::BondCatalog* dst_cat = dst_acc.bond_catalog(d);
					dst_cat->bond_tag[dst_slot] = src_cat->bond_tag[next];
					dst_cat->liq[dst_slot] = src_cat->liq[next];
				}

				const int r = atomicAdd(&in.tunnel_removal_counts[L], 1);
				in.tunnel_removals[L][r] = make_int2(d, next);
			}
		}
	}

	struct TunnelCommitLaunch {
		static void execute(const MechTickInput& in,
		                    const data_set::DomainAccessor& front,
		                    const data_set::DomainAccessor& back,
		                    const int domains_count,
		                    const core::log::GpuLogBufferDesc& gpu_log,
		                    cudaStream_t stream)
		{
			if (in.tunnel_entry_count <= 0 || domains_count <= 0) return;
			constexpr int BLOCK = 128;
			const int blocks = (domains_count + BLOCK - 1) / BLOCK;
			mech_tunnel_commit_kernel<<<blocks, BLOCK, 0, stream>>>(
				in, front, back, domains_count, gpu_log);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
