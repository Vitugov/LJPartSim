#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/fields/fields_state.h"
// quarter_of / QUARTERS / FAR_BLOCK_SIZE — the far-tier vocabulary shared
// with the force path (the measurement kernels mirror it, never modify it).
#include "physics/fields/gravity/gravity_domain_com.cuh"
// coulomb_pair_potential_unit (the primitive next to the force, the P2
// precedent) + the shared packed-list walker for the ChargePairList U-pass.
#include "physics/fields/coulomb/coulomb_pair.cuh"
#include "physics/lj/pairlist/pairlist_walk.cuh"
#include "data_set/structures/domain_workspace.h"
#include "data_set/structures/coulomb_workspace.h"
#include "kernel_launcher/shared_memory_layout.cuh"
#include "core/configs/energy_config.h"
#include "core/configs/fields_config.h"
#include "core/domain_offset.h"
#include "gcore/cuda_error_check.h"

// ============================================================================
// Energymeter field-potential kernels (v1.5, plan §C) — the u_grav /
// u_coulomb columns. Observer rules unchanged: these kernels write ONLY the
// meter section of DomainWorkspace and the φ scratch grids owned by
// FieldsController (never read by the force path). They ride the measurement
// group of the Stage under a DOUBLE gate (energymeter_on && fields_on) and
// consume the force prep's products of the SAME update (ρ splats, quarter
// COMs) — fresh by ring order, zero drift.
//
// Anti-double-count: the φ tables/profile are built from the SAME split
// functions the force tables bake (field_kernel_table.h) — grid share ×T,
// far share ×(1−T), Coulomb pair/grid ×S/×(1−S) — so U' == −F along every
// seam by construction (host-unit-proven).
// ============================================================================

namespace particle_craft::physics_engine::measurement
{
	// ------------------------------------------------------------------------
	// Scalar φ convolution — the float twin of fields::convolve_field_kernel
	// (same tile/staging/paired-column scheme; see the original for the full
	// rationale). The ring-clip early-outs stay VALID for φ: both φ tables are
	// exactly zero outside the same one-domain ring (φ(r ≥ cutoff) = 0).
	// ------------------------------------------------------------------------
	static __global__ void meter_phi_convolve_kernel(
		data_set::DomainAccessor accessor,
		igw::DomainOffsets** offsets,
		const fields::FieldGridDesc grid,
		const float* __restrict__ phi_table,
		const float* __restrict__ grid_source,
		float* __restrict__ phi_grid,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		if (accessor.get_domain(domain_idx) == nullptr) return;
		const int2 dom = offsets[domain_idx]->domain_offset;
		if (!grid.contains_domain(dom)) return;

		const int k = grid.cells_per_domain;
		const int half = k / 2;
		const int span = 2 * k + 1;
		const int staged = 3 * k;
		const int tile_x = (dom.x - grid.origin.x) * k;
		const int tile_y = (dom.y - grid.origin.y) * k;

		extern __shared__ float sh_src[];          // [staged*staged] + rowsum[staged]
		float* sh_rowsum = sh_src + staged * staged;

		for (int idx = threadIdx.x; idx < staged * staged; idx += blockDim.x) {
			const int sy = idx / staged;
			const int sx = idx - sy * staged;
			const int gx = tile_x - k + sx;
			const int gy = tile_y - k + sy;
			float v = 0.0f;
			if (gx >= 0 && gx < grid.cells_x && gy >= 0 && gy < grid.cells_y) {
				v = grid_source[gy * grid.cells_x + gx];
			}
			sh_src[idx] = v;
		}
		__syncthreads();
		for (int row = threadIdx.x; row < staged; row += blockDim.x) {
			float s = 0.0f;
			const float* r = &sh_src[row * staged];
			for (int x = 0; x < staged; ++x) s += fabsf(r[x]);
			sh_rowsum[row] = s;
		}
		__syncthreads();

		__shared__ int sh_any;
		if (threadIdx.x == 0) {
			float total = 0.0f;
			for (int row = 0; row < staged; ++row) total += sh_rowsum[row];
			sh_any = (total != 0.0f) ? 1 : 0;
		}
		__syncthreads();

		const int pair = threadIdx.x % half;
		const int ly = threadIdx.x / half;
		if (ly >= k) return;
		const int lxa = pair * 2;

		if (sh_any == 0) {
			const int out = (tile_y + ly) * grid.cells_x + (tile_x + lxa);
			phi_grid[out] = 0.0f;
			phi_grid[out + 1] = 0.0f;
			return;
		}

		float pa = 0.0f, pb = 0.0f;
		for (int oy = -k; oy <= k; ++oy) {
			const int row = k + ly + oy;
			if (sh_rowsum[row] == 0.0f) continue;
			const int ext = __float2int_rd(sqrtf(static_cast<float>(k * k - oy * oy)));
			const float* src_row = &sh_src[row * staged + (lxa + k)];
			const float* trow = &phi_table[(k - oy) * span];
			for (int s = -ext; s <= ext + 1; ++s) {
				const float rho = src_row[s];
				if (rho == 0.0f) continue;
				const int idx_a = k - s;
				if (s <= ext) {
					pa += rho * __ldg(&trow[idx_a]);
				}
				const int idx_b = idx_a + 1;
				if (idx_b <= 2 * k) {
					pb += rho * __ldg(&trow[idx_b]);
				}
			}
		}
		const int out = (tile_y + ly) * grid.cells_x + (tile_x + lxa);
		phi_grid[out] = pa;
		phi_grid[out + 1] = pb;
	}

	// ------------------------------------------------------------------------
	// Far-tier φ at each target quarter — the potential twin of
	// fields::quarter_far_kernel. The radial profile bakes the law AND the
	// (1−T) window; below the taper start it is a CONSTANT plateau (the
	// honest primitive: zero far force, accumulated far energy).
	//
	// ALL source quarters are included — j == tq too. The force kernel skips
	// them (w == 0), but the potential of any block pair closer than the
	// taper start is the plateau CONSTANT, and including every pair makes the
	// booked sum ½·Σ_ab M_a·M_b·φ(d_ab) continuous under quarter migration
	// (a molecule crossing a quarter boundary moves mass between M terms
	// whose φ is the same plateau — no step). The price is the self-energy
	// constant ½·Σm²·plateau inside the booked U — composition-fixed, drift-
	// gate-irrelevant; the floor test subtracts it analytically.
	// ------------------------------------------------------------------------
	__device__ __forceinline__ float phi_far_profile_eval(
		const float* __restrict__ profile, const float inv_step, const float r)
	{
		constexpr int N = core::config::fields::PHI_FAR_PROFILE_SAMPLES;
		const float x = r * inv_step;
		if (x >= static_cast<float>(N - 1)) return 0.0f;
		const int i = static_cast<int>(x);
		const float f = x - static_cast<float>(i);
		return profile[i] + (profile[i + 1] - profile[i]) * f;
	}

	static __global__ void meter_phi_far_kernel(
		igw::DomainOffsets** offsets,
		const fields::FieldGridDesc grid,
		const float4* __restrict__ quarter_com,
		const float* __restrict__ profile,
		const float inv_step,
		float* phi_far,
		const int domains_count)
	{
		namespace pf = physics_engine::fields;
		const int tq = blockIdx.x;
		if (tq >= domains_count * pf::QUARTERS) return;
		const int domain_idx = tq / pf::QUARTERS;
		const int q = tq - domain_idx * pf::QUARTERS;

		// Evaluation point: the quarter's mass COM, geometric center when
		// empty — the force kernel's rule, mirrored.
		const float4 ct = quarter_com[tq];
		const int2 di = offsets[domain_idx]->domain_offset;
		float px, py;
		if (ct.x > 0.0f) {
			px = ct.y / ct.x;
			py = ct.z / ct.x;
		} else {
			const float half_w = 0.5f * core::config::domains::WIDTH_F;
			const float half_h = 0.5f * core::config::domains::HEIGHT_F;
			px = (di.x - grid.origin.x) * core::config::domains::WIDTH_F
			   + ((q & 1) ? 1.5f : 0.5f) * half_w;
			py = (di.y - grid.origin.y) * core::config::domains::HEIGHT_F
			   + ((q >> 1) ? 1.5f : 0.5f) * half_h;
		}

		float acc = 0.0f;
		const int total = domains_count * pf::QUARTERS;
		for (int j = threadIdx.x; j < total; j += blockDim.x) {
			const float4 cj = quarter_com[j];
			if (cj.x <= 0.0f) continue;
			const float rx = cj.y / cj.x - px;
			const float ry = cj.z / cj.x - py;
			acc += cj.x * phi_far_profile_eval(profile, inv_step,
				sqrtf(rx * rx + ry * ry));
		}

		__shared__ float sh_acc[pf::FAR_BLOCK_SIZE];
		sh_acc[threadIdx.x] = acc;
		__syncthreads();
		for (int stride = pf::FAR_BLOCK_SIZE / 2; stride > 0; stride >>= 1) {
			if (threadIdx.x < stride) {
				sh_acc[threadIdx.x] += sh_acc[threadIdx.x + stride];
			}
			__syncthreads();
		}
		if (threadIdx.x == 0) {
			phi_far[tq] = sh_acc[0];
		}
	}

	// ------------------------------------------------------------------------
	// Gravity U sample (column 7): one block per domain, threads stride the
	// molecules; u_i = ½·G·m_i·(bilinear(φ-grid) + φ_far[quarter]). The ½
	// kills the pair double count (every pair is booked from both members);
	// self-cell = 0 in the table keeps in-cell pairs out (the LJ near field
	// owns them, F11-R4). Per-molecule doubles quantized to the 2⁻²⁴ meter
	// grid BEFORE the int64 block reduction (D2 rule); one block per domain =
	// the sole writer of its u_grav -> plain store (the zero kernel ran in
	// the same group; domains outside the rect keep the zero, G13).
	// ------------------------------------------------------------------------
	static constexpr int METER_USAMPLE_BLOCK = 256;

	__device__ __forceinline__ float sample_phi_bilinear(
		const fields::FieldGridDesc& grid, const float* __restrict__ phi,
		const int2 dom, const float2 local_pos)
	{
		const float2 cc = grid.cell_coord(dom, local_pos);
		const float gx = cc.x - 0.5f;
		const float gy = cc.y - 0.5f;
		const int cx = static_cast<int>(floorf(gx));
		const int cy = static_cast<int>(floorf(gy));
		const float fx = gx - cx;
		const float fy = gy - cy;
		const int x0 = max(0, min(cx, grid.cells_x - 1));
		const int x1 = max(0, min(cx + 1, grid.cells_x - 1));
		const int y0 = max(0, min(cy, grid.cells_y - 1));
		const int y1 = max(0, min(cy + 1, grid.cells_y - 1));
		const float p00 = phi[y0 * grid.cells_x + x0];
		const float p10 = phi[y0 * grid.cells_x + x1];
		const float p01 = phi[y1 * grid.cells_x + x0];
		const float p11 = phi[y1 * grid.cells_x + x1];
		return p00 * (1.0f - fx) * (1.0f - fy) + p10 * fx * (1.0f - fy)
		     + p01 * (1.0f - fx) * fy          + p11 * fx * fy;
	}

	static __global__ void meter_grav_usample_kernel(
		data_set::DomainAccessor accessor,
		data_set::DomainWorkspaceAccessor workspaces,
		igw::DomainOffsets** offsets,
		const fields::FieldGridDesc grid,
		const float* __restrict__ phi_grid,
		const float* __restrict__ phi_far,
		const float* __restrict__ mass_table,
		const float g,
		const int domains_count)
	{
		namespace pf = physics_engine::fields;
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = accessor.get_domain(domain_idx);
		if (domain == nullptr) return;
		const int2 dom = offsets[domain_idx]->domain_offset;
		if (!grid.contains_domain(dom)) return;

		const float* far_q = &phi_far[domain_idx * pf::QUARTERS];
		int count = static_cast<int>(domain->molecules_count);
		if (count > DomOps::Cfg::MOLECULES_LIMIT) count = DomOps::Cfg::MOLECULES_LIMIT;

		long long u_quanta = 0;
		for (int i = threadIdx.x; i < count; i += blockDim.x) {
			const float2 pos = domain->molecules.position[i];
			const float m = mass_table[domain->molecules.molecule_type_id[i].index()];
			const double phi = static_cast<double>(
				sample_phi_bilinear(grid, phi_grid, dom, pos))
				+ static_cast<double>(far_q[pf::quarter_of(pos)]);
			const double u = 0.5 * static_cast<double>(g)
				* static_cast<double>(m) * phi;
			u_quanta += __double2ll_rn(u * core::config::energy::METER_INV_QUANTUM);
		}

		__shared__ long long sh[METER_USAMPLE_BLOCK];
		sh[threadIdx.x] = u_quanta;
		__syncthreads();
		for (int s = blockDim.x / 2; s > 0; s >>= 1) {
			if (threadIdx.x < static_cast<unsigned>(s)) {
				sh[threadIdx.x] += sh[threadIdx.x + s];
			}
			__syncthreads();
		}
		if (threadIdx.x == 0) {
			workspaces.workspace(domain_idx)->measurement.u_grav = sh[0];
		}
	}

	// ------------------------------------------------------------------------
	// Coulomb pair-U pass (the u_coulomb pair share): the MeterPpass image
	// over the charge machinery — ChargeSpDataH1 staged to shared, the packed
	// ChargePairList walked via the shared walk_pairlist, ½ per side, the
	// EXACT primitive of the applied force (coulomb_pair_potential_unit,
	// ×min(λi,λj) — the force's rule mirrored). Positions are staged straight
	// from win_spatial: at the Stage point the once-per-update position pass
	// has run and nothing has moved (П.2); the narrow-loop force kernel
	// recomputes poses only because it runs inside the Loop.
	// No contribution clip: the capped law bounds |u_pair| by
	// PREF·q_max²·U(0) ≈ 1.3e5 — far under METER_PAIR_U_CLIP by construction.
	// ------------------------------------------------------------------------
	static constexpr int METER_COULOMB_BLOCK = 256;

	using MeterCoulombShmem = SharedLayout<
		Slot<data_set::lj_pos_t, core::config::fields::CHARGE_WIN_LIMIT>,     // 0: positions
		Slot<data_set::ChargeLambda, core::config::fields::CHARGE_WIN_LIMIT>, // 1: fp16 q + λ
		Slot<long long, METER_COULOMB_BLOCK>>;                                // 2: reduce

	static __global__ void meter_coulomb_ppass_kernel(
		KernelDataSet data, const float r_pair, const int domains_count)
	{
		namespace cfg = core::config::fields;
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::CoulombWorkspace& ws = *data.workspaces.coulomb(domain_idx);

		extern __shared__ char shared_mem[];
		auto* sh_pos = MeterCoulombShmem::get<0>(shared_mem);
		auto* sh_ql = MeterCoulombShmem::get<1>(shared_mem);
		auto* sh_reduce = MeterCoulombShmem::get<2>(shared_mem);

		const int thread_idx = threadIdx.x;
		const int block_size = blockDim.x;

		data_set::ChargeSpDataH1& win = ws.win_spatial;
		int win_count = win.layout.total_elements;
		if (win_count > cfg::CHARGE_WIN_LIMIT) win_count = cfg::CHARGE_WIN_LIMIT;
		for (int i = thread_idx; i < win_count; i += block_size) {
			sh_pos[i] = win.position[i];
			sh_ql[i] = win.charge_lambda[i];
		}
		__syncthreads();

		const float r_pair_sq = r_pair * r_pair;
		long long u_quanta = 0;
		const int dom_count = ws.dom_count;
		for (int t = thread_idx; t < dom_count; t += block_size) {
			// Pack-0 hoist (depends only on t) — the LJ scheduling pattern.
			const auto pack0 = ws.charge_pairlist.partners[0][t];
			const uint16_t win_idx = ws.dom_to_win[t];
			const float2 pos = sh_pos[win_idx].to_float2();
			const data_set::ChargeLambda my_ql = sh_ql[win_idx];
			const float pref_qi = cfg::COULOMB_PREFACTOR
				* __half2float(my_ql.charge);
			const float my_lambda = my_ql.lambda.get_index();

			double u_site = 0.0;
			lj::pairlist::walk_pairlist(ws.charge_pairlist, t, pack0,
				win_idx, win_count,
				[&](const uint16_t j)
				{
					const float2 jp = sh_pos[j].to_float2();
					const float dx = pos.x - jp.x;
					const float dy = pos.y - jp.y;
					const float r_sq = dx * dx + dy * dy;
					if (r_sq > r_pair_sq) return;   // the force's early-out
					const data_set::ChargeLambda jq = sh_ql[j];
					const float pair_lambda =
						fminf(my_lambda, jq.lambda.get_index());
					const float u = pair_lambda * pref_qi
						* __half2float(jq.charge)
						* fields::coulomb_pair_potential_unit(sqrtf(r_sq), r_pair);
					u_site += static_cast<double>(u);
				},
				[](const uint16_t) {});   // OOB: build-time drop discipline
			// ½ per side: every pair is visited from both owners.
			u_quanta += __double2ll_rn(0.5 * u_site
				* core::config::energy::METER_INV_QUANTUM);
		}

		sh_reduce[thread_idx] = u_quanta;
		__syncthreads();
		for (int s = block_size / 2; s > 0; s >>= 1) {
			if (thread_idx < s) sh_reduce[thread_idx] += sh_reduce[thread_idx + s];
			__syncthreads();
		}
		if (thread_idx != 0) return;
		// += over the zeroed base: order vs the grid U-sample is irrelevant
		// (both stream-ordered single-writer adds after meter_zero).
		data.workspaces.workspace(domain_idx)->measurement.u_coulomb += sh_reduce[0];
	}

	// ------------------------------------------------------------------------
	// Coulomb grid-U sample (the u_coulomb grid share): the sample_coulomb
	// mirror — per molecule PER SITE, u += ½·q_site·bilinear(φ_c-grid) with
	// the RAW charge (the grid tier splats raw; λ stays a pair-zone rule —
	// the force decision mirrored). PREF is baked in the φ_c table. No far
	// tier: the Coulomb grid is screened by design beyond one domain.
	// ------------------------------------------------------------------------
	static __global__ void meter_coulomb_usample_kernel(
		data_set::DomainAccessor accessor,
		data_set::DomainWorkspaceAccessor workspaces,
		igw::DomainOffsets** offsets,
		const fields::FieldGridDesc grid,
		const float* __restrict__ phi_grid,
		const float2* __restrict__ charge_rel_pos,
		const __half* __restrict__ charge_q,
		const uint8_t* __restrict__ charge_count,
		const int domains_count)
	{
		const int domain_idx = blockIdx.x;
		if (domain_idx >= domains_count) return;
		data_set::Domain* domain = accessor.get_domain(domain_idx);
		if (domain == nullptr) return;
		const int2 dom = offsets[domain_idx]->domain_offset;
		if (!grid.contains_domain(dom)) return;

		int count = static_cast<int>(domain->molecules_count);
		if (count > DomOps::Cfg::MOLECULES_LIMIT) count = DomOps::Cfg::MOLECULES_LIMIT;

		long long u_quanta = 0;
		for (int i = threadIdx.x; i < count; i += blockDim.x) {
			const uint16_t mol_type = domain->molecules.molecule_type_id[i].index();
			const int n_charges = charge_count[mol_type];
			if (n_charges == 0) continue;
			const float2 mol_pos = domain->molecules.position[i];
			const float2 cs = domain->molecules.orientation[i].cos_sin();
			double u_mol = 0.0;
			for (int r = 0; r < n_charges; ++r) {
				const float2 rel = charge_rel_pos[
					mol_type * core::config::validation::CHARGES_PER_MOLECULE_LIMIT + r];
				const float rx = rel.x * cs.x - rel.y * cs.y;
				const float ry = rel.x * cs.y + rel.y * cs.x;
				const float2 site = make_float2(mol_pos.x + rx, mol_pos.y + ry);
				const float q = __half2float(charge_q[
					mol_type * core::config::validation::CHARGES_PER_MOLECULE_LIMIT + r]);
				u_mol += 0.5 * static_cast<double>(q)
					* static_cast<double>(sample_phi_bilinear(grid, phi_grid, dom, site));
			}
			u_quanta += __double2ll_rn(u_mol * core::config::energy::METER_INV_QUANTUM);
		}

		__shared__ long long sh[METER_USAMPLE_BLOCK];
		sh[threadIdx.x] = u_quanta;
		__syncthreads();
		for (int s = blockDim.x / 2; s > 0; s >>= 1) {
			if (threadIdx.x < static_cast<unsigned>(s)) {
				sh[threadIdx.x] += sh[threadIdx.x + s];
			}
			__syncthreads();
		}
		if (threadIdx.x == 0) {
			workspaces.workspace(domain_idx)->measurement.u_coulomb += sh[0];
		}
	}

	// ------------------------------------------------------------------------
	// Raw-launch wrapper — the "measure.fields" record body. Mirrors the
	// fields-prep launch pattern: the POD's active flags select the
	// sub-launches.
	// ------------------------------------------------------------------------
	struct EnergymeterFieldsPhase {
		static void execute(const fields::FieldsTickInput& in,
			const KernelDataSet& data,
			igw::DomainOffsets** offsets,
			const int domains_count, cudaStream_t stream)
		{
			if (domains_count <= 0) return;
			const fields::FieldGridDesc& grid = in.grid;

			if (in.gravity.active) {
				const fields::GravityTickInput& gravity = in.gravity;
				// φ grid: memset covers rect cells with no active domain (the
				// convolve writes only contained tiles — the force-path rule).
				CHECK_CUDA_ERROR(cudaMemsetAsync(gravity.phi_grid, 0,
					static_cast<size_t>(grid.total_cells()) * sizeof(float), stream));
				const int k = grid.cells_per_domain;
				const int conv_threads = (k / 2) * k;
				const size_t conv_shmem =
					(static_cast<size_t>(3 * k) * (3 * k) + 3 * k) * sizeof(float);
				meter_phi_convolve_kernel<<<domains_count, conv_threads,
					conv_shmem, stream>>>(
					data.domain_accessor, offsets, grid, gravity.phi_table,
					gravity.grid_source, gravity.phi_grid, domains_count);
				meter_phi_far_kernel<<<domains_count * physics_engine::fields::QUARTERS,
					physics_engine::fields::FAR_BLOCK_SIZE, 0, stream>>>(
					offsets, grid, gravity.domain_com, gravity.phi_far_profile,
					gravity.phi_far_inv_step, gravity.phi_far, domains_count);
				meter_grav_usample_kernel<<<domains_count, METER_USAMPLE_BLOCK,
					0, stream>>>(
					data.domain_accessor, data.workspaces, offsets, grid,
					gravity.phi_grid, gravity.phi_far, gravity.mass_table,
					gravity.g, domains_count);
			}

			if (in.coulomb.active) {
				const fields::CoulombTickInput& coulomb = in.coulomb;
				meter_coulomb_ppass_kernel<<<domains_count, METER_COULOMB_BLOCK,
					MeterCoulombShmem::BYTES, stream>>>(
					data, coulomb.r_pair, domains_count);
				CHECK_CUDA_ERROR(cudaMemsetAsync(coulomb.phi_grid, 0,
					static_cast<size_t>(grid.total_cells()) * sizeof(float), stream));
				const int k = grid.cells_per_domain;
				const int conv_threads = (k / 2) * k;
				const size_t conv_shmem =
					(static_cast<size_t>(3 * k) * (3 * k) + 3 * k) * sizeof(float);
				meter_phi_convolve_kernel<<<domains_count, conv_threads,
					conv_shmem, stream>>>(
					data.domain_accessor, offsets, grid, coulomb.phi_table,
					coulomb.grid_source, coulomb.phi_grid, domains_count);
				meter_coulomb_usample_kernel<<<domains_count, METER_USAMPLE_BLOCK,
					0, stream>>>(
					data.domain_accessor, data.workspaces, offsets, grid,
					coulomb.phi_grid, coulomb.charge_rel_pos, coulomb.charge_q,
					coulomb.charge_count, domains_count);
			}
		}
	};
}
