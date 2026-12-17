#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/measurement/energymeter_state.h"
#include "data_set/structures/domain_workspace.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "kernel_launcher/kernel_launcher_shortcut.cuh"
// Pair physics: get_pair_lj_parameters + compute_pair_potential (the exact
// primitive of the applied force — the mirror contract lives THERE, next to
// compute_interaction).
#include "physics/lj/forces/lj_force_math.cuh"
// The shared packed partner-list walker (pack decode + prefetch + OOB guard).
#include "physics/lj/pairlist/pairlist_walk.cuh"
#include "core/log/gpu_log_desc.cuh"
#include "core/domain_offset.h"
#include "core/configs/domains_config.h"
#include "core/configs/lj_config.h"
#include "core/configs/energy_config.h"
#include "physics/helpers/palette_shared.cuh"

// ============================================================================
// Energymeter phase (raw-launch, F5 pattern) — the measurement group of the
// Stage transition, right after the Verlet build (design §2.3, plan §A П.1):
//   Zero -> [M-pass, commit 2] -> [P-pass, commit 3] -> Finalize,
// per layer (RecordInner sweep — no kernel ever touches both layers).
//
// The kernels read ONLY always-existing state (design §2.4): molecule SoA,
// prep-built window arrays, lookups, and the meter section of the always-
// present DomainWorkspace. They never write simulation state — dormant or
// active, the trajectory is bit-identical (the observer invariant).
// ============================================================================

namespace particle_craft::physics_engine::measurement
{
	// Zero the meter section of the active domains. Runs at the head of every
	// measured update, before the passes — C0 п.5: the section is per-update
	// scratch, fully rewritten before the finalize aggregation.
	static __global__ void meter_zero_stock_kernel(
		data_set::DomainWorkspaceAccessor workspaces, const int domains_count)
	{
		const int d = blockIdx.x * blockDim.x + threadIdx.x;
		if (d >= domains_count) return;
		data_set::MeasurementWorkspace& m = workspaces.workspace(d)->measurement;
		m.e_kin_trans = 0;
		m.e_kin_rot   = 0;
		m.e_buf       = 0;
		m.e_chem      = 0;
		m.u_ext       = 0;
		m.u_lj        = 0;
		m.u_grav      = 0;
		m.u_coulomb   = 0;
		m.mol_count   = 0;
		m.saturations = 0;
	}

	// Full reset — SetEnergyMeter only: clean bytes across the layer's full
	// slot capacity (hygiene; the section holds no cross-update state), the
	// v2 flow gate stamped to the session state (1 = live, 0 = off), and the
	// DOMAIN flow slots of resident domains zeroed (a session starts from a
	// clean ledger; paged-out domains are unreachable here — the accepted
	// stale-flow caveat, gates live on const-active).
	static __global__ void meter_reset_all_kernel(
		data_set::DomainWorkspaceAccessor workspaces,
		data_set::DomainAccessor accessor,
		const int capacity, const uint32_t flow_on)
	{
		const int d = blockIdx.x * blockDim.x + threadIdx.x;
		if (d >= capacity) return;
		data_set::MeasurementWorkspace& m = workspaces.workspace(d)->measurement;
		m.e_kin_trans = 0;
		m.e_kin_rot   = 0;
		m.e_buf       = 0;
		m.e_chem      = 0;
		m.u_ext       = 0;
		m.u_lj        = 0;
		m.u_grav      = 0;
		m.u_coulomb   = 0;
		m.mol_count   = 0;
		m.saturations = 0;
		m.flow_on     = flow_on;
		data_set::Domain* domain = accessor.get_domain(d);
		if (domain != nullptr) {
			domain->meter_w_thermostat = 0;
			domain->meter_fade_shortfall = 0;
			domain->meter_w_mech = 0;
		}
	}

	static constexpr int MPASS_BLOCK = 256;

	// M-pass (molecule pass, design §3.1 columns 1-4): one block per domain,
	// threads stride the molecules. Reads ONLY always-existing state (§2.4):
	// the molecule SoA + the mass/inertia lookups; (gx, gy) ride as host args.
	// Every per-molecule contribution is computed in double and quantized to
	// the int64 meter grid (round-to-nearest) BEFORE the integer reduction —
	// integer addition is associative, the result is order-free (D2 rule).
	// Frozen-skin molecules are counted with their STORED velocity (constant
	// while frozen — plan §A П.3; no neighbor topology enters this kernel).
	// The block is the ONLY writer of its domain's stock fields -> plain
	// stores, no atomics (the zero kernel ran in the same group).
	static __global__ void meter_mpass_kernel(
		data_set::DomainAccessor accessor,
		data_set::DomainWorkspaceAccessor workspaces,
		data_set::LookupTables lookups,
		igw::DomainOffsets** offsets,
		const float2 g,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = accessor.get_domain(domain_idx);
		if (domain == nullptr) return;
		int count = static_cast<int>(domain->molecules_count);
		if (count > DomOps::Cfg::MOLECULES_LIMIT) count = DomOps::Cfg::MOLECULES_LIMIT;

		// World-absolute origin of this domain (u_ext reference = world origin,
		// design §4.2; double keeps far-from-origin scenes exact).
		const int2 dom = offsets[domain_idx]->domain_offset;
		const double dom_x = static_cast<double>(dom.x)
			* static_cast<double>(core::config::domains::WIDTH_F);
		const double dom_y = static_cast<double>(dom.y)
			* static_cast<double>(core::config::domains::HEIGHT_F);
		const bool with_gravity = (g.x != 0.0f) || (g.y != 0.0f);

		long long kin_trans = 0, kin_rot = 0, e_buf = 0, e_chem = 0, u_ext = 0;
		int n = 0;
		for (int i = threadIdx.x; i < count; i += blockDim.x) {
			const uint16_t type = domain->molecules.molecule_type_id[i].index();
			const float inv_m = lookups.catalog.inv_mass_of(type);
			const double m = (inv_m > 0.0f) ? (1.0 / static_cast<double>(inv_m)) : 0.0;

			// Stock chemistry (owner 2026-07-15): the per-type formation
			// energy — a reaction is a composition change, so its energy is
			// STATE here, honest at any stride, no event-time booking.
			const double ce = lookups.catalog.chemical_energy_of(type);
			e_chem += __double2ll_rn(ce * core::config::energy::METER_INV_QUANTUM);

			const float2 v = domain->molecules.velocity[i];
			const double e_tr = 0.5 * m
				* (static_cast<double>(v.x) * v.x + static_cast<double>(v.y) * v.y);
			kin_trans += __double2ll_rn(e_tr * core::config::energy::METER_INV_QUANTUM);

			// Single-site types carry inv_moment == 0 -> rotation contributes 0
			// (plan §A П.4 — the guard IS the branch below).
			const float inv_moi = lookups.catalog.inv_moi_of(type);
			if (inv_moi > 0.0f) {
				const double w = domain->molecules.angular_velocity[i].to_float();
				const double e_rot = 0.5 * w * w / static_cast<double>(inv_moi);
				kin_rot += __double2ll_rn(e_rot * core::config::energy::METER_INV_QUANTUM);
			}

			// e_int is ALREADY integer (native 2^-7 quanta) — summed losslessly.
			e_buf += static_cast<long long>(domain->molecules.e_int[i]);

			if (with_gravity) {
				const float2 pos = domain->molecules.position[i];
				const double u = -m * (static_cast<double>(g.x) * (dom_x + pos.x)
				                     + static_cast<double>(g.y) * (dom_y + pos.y));
				u_ext += __double2ll_rn(u * core::config::energy::METER_INV_QUANTUM);
			}
			++n;
		}

		// Block reduction of the per-thread sums (shared array reused).
		__shared__ long long sh[MPASS_BLOCK];
		long long* dst[5] = { &kin_trans, &kin_rot, &e_buf, &e_chem, &u_ext };
		long long totals[5];
		for (int kind = 0; kind < 5; ++kind) {
			sh[threadIdx.x] = *dst[kind];
			__syncthreads();
			for (int s = blockDim.x / 2; s > 0; s >>= 1) {
				if (threadIdx.x < static_cast<unsigned>(s)) {
					sh[threadIdx.x] += sh[threadIdx.x + s];
				}
				__syncthreads();
			}
			totals[kind] = sh[0];
			__syncthreads();
		}
		sh[threadIdx.x] = n;
		__syncthreads();
		for (int s = blockDim.x / 2; s > 0; s >>= 1) {
			if (threadIdx.x < static_cast<unsigned>(s)) {
				sh[threadIdx.x] += sh[threadIdx.x + s];
			}
			__syncthreads();
		}

		if (threadIdx.x != 0) return;
		data_set::MeasurementWorkspace& out =
			workspaces.workspace(domain_idx)->measurement;
		out.e_kin_trans = totals[0];
		out.e_kin_rot   = totals[1];
		out.e_buf       = totals[2];
		out.e_chem      = totals[3];
		out.u_ext       = totals[4];
		out.mol_count   = static_cast<uint32_t>(sh[0]);
	}

	// ------------------------------------------------------------------------
	// P-pass (pair pass, design §3.1 column 5 + §4.1): the u_lj potential as
	// the EXACT primitive of the applied pair force. The pair physics
	// (compute_pair_potential + its mirror contract with compute_interaction)
	// lives in lj_force_math.cuh next to the force; here stays the meter
	// bookkeeping only (clip + ½ per side + quantization).
	//
	// A kernel_launcher Operation (same skeleton as LJInteractionOperation):
	// window staged to shared, partner packs walked per dom site via the
	// shared walk_pairlist, with a SCALAR output: each site books ½ of every
	// pair it sees (pairs are visited from both sides — active-frozen and
	// cross-domain pairs get weight 1 total, plan §A П.3). Per-site sums are
	// computed in double, quantized to the 2^-24 meter grid, and reduced in
	// int64 (order-free, D2 rule). One block per domain = the sole writer of
	// its u_lj/saturations -> plain stores.
	// ------------------------------------------------------------------------
	struct MeterPpassOperation {
		using Data = KernelDataSet;
		using GridMap = kernel_launcher::PerDomainElementGrid<
			kernel_launcher::StrideTraversal>;

		static constexpr int BLOCK_SIZE = 256;

		// The LJInteraction staging minus the molecular lookups (no
		// per-molecule scatter here) plus the int64 reduction slot.
		using Shmem = SharedLayout<
			Slot<palette::PalPotentialsShared>,                     // 0: sh_potentials (palette, whole)
			Slot<data_set::lj_pos_t, WinH1Ops::Cfg::LJ_LIMIT>,      // 1: sh_positions
			Slot<data_set::LjTypeLambda, WinH1Ops::Cfg::LJ_LIMIT>,  // 2: sh_lj_type_lambda
			Slot<long long, BLOCK_SIZE>>;                           // 3: sh_reduce
		static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = Shmem::BYTES;
		static constexpr size_t STATIC_SHARED_MEMORY_BYTES = 0;

		__device__ __forceinline__
		static void process(const Data& data, const int domains_count)
		{
			const int domain_idx = GridMap::domain_idx();
			data_set::LJWorkspace& lj_data =
				data.workspaces.workspace(domain_idx)->lj_data;

			extern __shared__ char shared_mem[];
			auto* sh_potentials = Shmem::get<0>(shared_mem);
			auto* sh_positions = Shmem::get<1>(shared_mem);
			auto* sh_lj_type_lambda = Shmem::get<2>(shared_mem);
			auto* sh_reduce = Shmem::get<3>(shared_mem);

			const int thread_idx = threadIdx.x;
			const int block_size = blockDim.x;
			sh_potentials->load_from(&lj_data.palette, thread_idx, block_size);

			int total_win_lj = lj_data.win_spatial.layout.total_elements;
			if (total_win_lj > WinH1Ops::Cfg::LJ_LIMIT) {
				total_win_lj = WinH1Ops::Cfg::LJ_LIMIT;   // anomaly already logged upstream
			}
			for (int w = thread_idx; w < total_win_lj; w += block_size) {
				sh_positions[w] = lj_data.win_spatial.position[w];
				sh_lj_type_lambda[w] = lj_data.win_spatial.lj_type_lambda[w];
			}
			__syncthreads();

			int dom_lj_count = lj_data.dom_spatial.layout.total_elements;
			if (dom_lj_count > core::config::lj::PER_DOMAIN_LIMIT) {
				dom_lj_count = core::config::lj::PER_DOMAIN_LIMIT;
			}

			long long u_quanta = 0;
			int clipped = 0;
			for (int dom_idx = thread_idx; dom_idx < dom_lj_count; dom_idx += block_size) {
				// Pack 0 hoisted to the top (depends only on dom_idx) — the
				// LJInteraction scheduling pattern; walk_pairlist prefetches
				// the rest one-ahead.
				const auto pack0 = lj_data.base_pairlist.partners[0][dom_idx];
				const uint16_t win_spatial_idx = lj_data.dom_spatial.to_win_spatial[dom_idx];
				const data_set::LjTypeLambda lj_type_lambda = sh_lj_type_lambda[win_spatial_idx];
				const data_set::LJPotential lj_type_data =
					sh_potentials->get(lj_type_lambda.lj_type);
				const float2 lj_pos = sh_positions[win_spatial_idx].to_float2();

				double u_site = 0.0;
				lj::pairlist::walk_pairlist(lj_data.base_pairlist, dom_idx, pack0,
					win_spatial_idx, total_win_lj,
					[&](const uint16_t neighbor_win_idx)
					{
						const data_set::LjTypeLambda neighbor_type_lambda =
							sh_lj_type_lambda[neighbor_win_idx];
						const lj::forces::LjPairParameters pair_parameters =
							lj::forces::get_pair_lj_parameters(
								lj_type_data, lj_type_lambda.lambda,
								sh_potentials->get(
									neighbor_type_lambda.lj_type),
								neighbor_type_lambda.lambda);
						float u = lj::forces::compute_pair_potential(pair_parameters,
							lj_pos, sh_positions[neighbor_win_idx].to_float2());
						if (fabsf(u) > core::config::energy::METER_PAIR_U_CLIP) {
							data.gpu_log.push_fields(core::log::METER_PAIR_U_CLIPPED,
								data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
								static_cast<uint32_t>(dom_idx),
								__float_as_uint(fabsf(u)), 0u);
							u = copysignf(core::config::energy::METER_PAIR_U_CLIP, u);
							++clipped;
						}
						u_site += static_cast<double>(u);
					},
					[](const uint16_t) {});   // OOB logged by the force pass
				// ½ per side: every pair is visited from both owners.
				u_quanta += __double2ll_rn(0.5 * u_site
					* core::config::energy::METER_INV_QUANTUM);
			}

			// Block reduction: int64 u sum, then the clip counter (array reused).
			sh_reduce[thread_idx] = u_quanta;
			__syncthreads();
			for (int s = block_size / 2; s > 0; s >>= 1) {
				if (thread_idx < s) sh_reduce[thread_idx] += sh_reduce[thread_idx + s];
				__syncthreads();
			}
			const long long u_total = sh_reduce[0];
			__syncthreads();
			sh_reduce[thread_idx] = clipped;
			__syncthreads();
			for (int s = block_size / 2; s > 0; s >>= 1) {
				if (thread_idx < s) sh_reduce[thread_idx] += sh_reduce[thread_idx + s];
				__syncthreads();
			}

			if (thread_idx != 0) return;
			data_set::MeasurementWorkspace& out =
				data.workspaces.workspace(domain_idx)->measurement;
			out.u_lj = u_total;
			out.saturations = static_cast<uint32_t>(sh_reduce[0]);
		}
	};

	static constexpr int FINALIZE_BLOCK = 256;

	// Finalize (ONE block per layer launch): sums the per-domain meter
	// sections into layer totals, fills the device-summed W slots of the
	// host-composed context, and pushes the record into the meter channel
	// (design decision 18 — the push_fields mechanics of the gpu_log rails).
	static __global__ void meter_finalize_kernel(
		data_set::DomainWorkspaceAccessor workspaces,
		data_set::DomainAccessor accessor,
		const int domains_count,
		MeterFinalizeContext ctx,
		const core::log::GpuLogBufferDesc channel,
		const int layer)
	{
		__shared__ long long sh[FINALIZE_BLOCK];

		// Device-summed kinds: 0 = mol_count (-> W_N_MOLECULES), 1..8 = the
		// stock columns (W_E_KIN_TRANS..W_U_COULOMB = slots 13..20),
		// 9 = saturations (-> W_SATURATIONS), 10 = the v2 thermostat-work
		// flow, 11 = the Ф′ fade-shortfall flow, 12 = the mech v2 drive work —
		// all CUMULATIVE, summed from the DOMAIN slots (a flow lives in the
		// structure that survives paging; owner 2026-07-16 / 2026-07-22).
		// W_N_EVENTS stays a v2 slot — the host context carries its zero.
		constexpr int KIND_COUNT = 13;
		for (int kind = 0; kind < KIND_COUNT; ++kind) {
			long long local = 0;
			for (int d = threadIdx.x; d < domains_count; d += blockDim.x) {
				if (kind >= 10) {
					const data_set::Domain* domain = accessor.get_domain(d);
					if (domain != nullptr) {
						local += (kind == 10) ? domain->meter_w_thermostat
						       : (kind == 11) ? domain->meter_fade_shortfall
						                      : domain->meter_w_mech;
					}
					continue;
				}
				const data_set::MeasurementWorkspace& m =
					workspaces.workspace(d)->measurement;
				switch (kind) {
				case 0:  local += static_cast<long long>(m.mol_count);   break;
				case 1:  local += m.e_kin_trans;                          break;
				case 2:  local += m.e_kin_rot;                            break;
				case 3:  local += m.e_buf;                                break;
				case 4:  local += m.e_chem;                               break;
				case 5:  local += m.u_ext;                                break;
				case 6:  local += m.u_lj;                                 break;
				case 7:  local += m.u_grav;                               break;
				case 8:  local += m.u_coulomb;                            break;
				default: local += static_cast<long long>(m.saturations);  break;
				}
			}
			sh[threadIdx.x] = local;
			__syncthreads();
			for (int s = blockDim.x / 2; s > 0; s >>= 1) {
				if (threadIdx.x < static_cast<unsigned>(s)) {
					sh[threadIdx.x] += sh[threadIdx.x + s];
				}
				__syncthreads();
			}
			if (threadIdx.x == 0) {
				const int slot = (kind == 0) ? W_N_MOLECULES
				               : (kind <= 8) ? 12 + kind
				               : (kind == 9) ? W_SATURATIONS
				               : (kind == 10) ? W_W_THERMOSTAT
				               : (kind == 11) ? W_U_FADE_SHORTFALL
				               : W_W_MECH;
				ctx.values[slot] = sh[0];
			}
			__syncthreads();
		}

		if (threadIdx.x != 0) return;

		// Serial pushes from one thread — the entry order inside the channel
		// buffer is deterministic (byte-identical files across identical runs).
		for (int part = 0; part < W_ENTRIES_PER_RECORD; ++part) {
			const int i0 = part * W_VALUES_PER_ENTRY;
			const int i1 = i0 + 1;
			const unsigned long long v0 =
				static_cast<unsigned long long>(ctx.values[i0]);
			const unsigned long long v1 = (i1 < W_VALUE_COUNT)
				? static_cast<unsigned long long>(ctx.values[i1]) : 0ull;
			channel.push_fields(w_code(layer, part),
				static_cast<uint32_t>(v0 & 0xFFFFFFFFull),
				static_cast<uint32_t>(v0 >> 32),
				static_cast<uint32_t>(v1 & 0xFFFFFFFFull),
				static_cast<uint32_t>(v1 >> 32));
		}
	}

	// --------------------------------------------------------------------
	// Raw-launch wrappers (the WSM record bodies / the controller reset).
	// --------------------------------------------------------------------
	struct EnergymeterPhase {
		static void execute_zero(const KernelDataSet& data,
			const int domains_count, cudaStream_t stream)
		{
			if (domains_count <= 0) return;
			constexpr int BLOCK = 128;
			const int grid = (domains_count + BLOCK - 1) / BLOCK;
			meter_zero_stock_kernel<<<grid, BLOCK, 0, stream>>>(
				data.workspaces, domains_count);
		}

		static void execute_mpass(const KernelDataSet& data,
			igw::DomainOffsets** offsets,
			const float2 g,
			const int domains_count, cudaStream_t stream)
		{
			if (domains_count <= 0) return;
			meter_mpass_kernel<<<domains_count, MPASS_BLOCK, 0, stream>>>(
				data.domain_accessor, data.workspaces, data.lookup_tables,
				offsets, g, domains_count);
		}

		static void execute_ppass(const KernelDataSet& data,
			const int domains_count, cudaStream_t stream)
		{
			if (domains_count <= 0) return;
			// launch<> takes a mutable ref; the kernel receives the bundle BY
			// VALUE anyway — a local copy keeps this entry point const-correct.
			KernelDataSet bundle = data;
			launch<MeterPpassOperation>(bundle, domains_count, stream);
		}

		static void execute_finalize(const KernelDataSet& data,
			const int domains_count,
			const MeterFinalizeContext& ctx,
			const core::log::GpuLogBufferDesc& channel,
			const int layer, cudaStream_t stream)
		{
			if (domains_count <= 0) return;
			meter_finalize_kernel<<<1, FINALIZE_BLOCK, 0, stream>>>(
				data.workspaces, data.domain_accessor, domains_count,
				ctx, channel, layer);
		}

		static void execute_reset_all(
			const data_set::DomainWorkspaceAccessor& workspaces,
			const data_set::DomainAccessor& accessor,
			const int capacity, const bool flow_on, cudaStream_t stream)
		{
			if (capacity <= 0 || workspaces.m_base == nullptr) return;
			constexpr int BLOCK = 128;
			const int grid = (capacity + BLOCK - 1) / BLOCK;
			meter_reset_all_kernel<<<grid, BLOCK, 0, stream>>>(
				workspaces, accessor, capacity, flow_on ? 1u : 0u);
		}
	};
}
