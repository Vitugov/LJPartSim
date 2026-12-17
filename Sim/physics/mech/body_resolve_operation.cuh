#pragma once

#include <cuda_runtime.h>
#include "physics/mech/mech_state.h"
#include "physics/helpers/acceleration_helpers.cuh"
#include "data_set/structures/domain.h"
#include "data_set/structures/domain_accessor.cuh"
#include "data_set/structures/domain_workspace_accessor.cuh"
#include "data_set/structures/lookup_tables.h"
#include "gcore/cuda_error_check.h"

namespace particle_craft::physics_engine::mech
{
	// ========================================================================
	// BodyResolve (mech v2 §4/§5; the v1 AccelExchange grew up) — the ONLY
	// physical coupling between the layers AND the anchor constraint site.
	// Runs in the narrow-iteration gap: both layers' forces are fully
	// accumulated, no integrator has consumed them yet (the integrator zeroes
	// the accumulators when it kicks). One thread per registry body:
	//
	//  1. FREE-DOF DYNAMICS — the Sigma convention ("two glued molecules",
	//     design §4): the body IS the sum of its payloads, so the common
	//     acceleration is the mass-weighted mean
	//         a* = (m_A a_A + m_B a_B) / (m_A + m_B),
	//         alpha* = (I_A alpha_A + I_B alpha_B) / (I_A + I_B),
	//     computed ONCE and written to EVERY existing payload — the untouched
	//     integrator then integrates them with identical inputs, so the
	//     payloads stay bit-identical automatically (no rollback, no
	//     correction — memory: twolayer_coupling_integration_math.md).
	//     A SINGLE-payload body has nothing to mix: its own accumulators
	//     stand (an empty payload has zero mass — design §4).
	//  2. ANCHOR CONSTRAINTS by mask, PER COMPONENT (design §5): a masked
	//     linear component gets the accumulator value encode(-g) (the
	//     integrator adds the global gravity AFTER decoding, so a plain zero
	//     would still let the body fall) plus a state re-pin (v = 0, position
	//     = the anchor) — quantization broke the exact -g cancellation
	//     (decode(encode(-g)) != -g by up to half a fixed-point quantum), so
	//     the pin is enforced by holding STATE. The residual quantization kick
	//     is confined to one sub-step: the position increment (eps*dt^2) is
	//     orders of magnitude below one float ULP of the coordinate and rounds
	//     away, and the boundary-exact v == 0 is restored by RegistryRefresh
	//     after every prep. A masked THETA is the same trick: the angular
	//     accumulator is zeroed, omega = 0 and the orientation is re-pinned to
	//     the anchor (pose_orientation is AUTHORITATIVE for a masked body).
	//     WHY THE LOCAL ANCHOR NEEDS NO FRAME TRANSLATION: domain-local frames
	//     differ by (grid.x*WIDTH, grid.y*HEIGHT), so the local value of a
	//     component changes only when THAT component's grid index changes —
	//     which requires motion along it, and a masked component never moves.
	//     (A free component keeps whatever the domain content says, so the
	//     rail / crank cases are exact without reading the domain offsets.)
	//
	// D2 / determinism — HONEST NOTE (design §4): the SAME-TYPE path is still
	// pure integer arithmetic on the fixed-point accumulators ((a+b)>>1, an
	// exact and order-free op), so legacy twin bodies keep the v1 int purity.
	// The MIXED-TYPE path goes through float weights and re-encodes — it is
	// NOT exact fixed-point arithmetic, but it IS deterministic: one thread
	// per body computes one value and writes it to every payload, so no order
	// or race can enter. (v1 wording claimed exactness for the whole kernel;
	// that was true only because both twins had one type by construction.)
	//
	// SIGMA CONVENTION CHANGES THE RESPONSE OF LEGACY BODIES x1/2 (equal
	// types: (a_A + a_B)/2 instead of a_A + a_B) — accepted by the owner; the
	// energymeter now measures the truth (KE of the body = the sum of the
	// per-layer counters).
	//
	// A body whose payload handle is unresolved (spawn not yet rebound /
	// DYING / paged out) is skipped — no half-coupling.
	// ========================================================================

	static constexpr int MECH_RESOLVE_BLOCK = 64;

	// Sigma-weighted mean of one generalized coordinate, expressed in INVERSE
	// weights (m = 1/inv_m):
	//   x* = (m_A x_A + m_B x_B)/(m_A + m_B) = (inv_B x_A + inv_A x_B)/(inv_A + inv_B)
	// — no division by an inverse is needed, so a ZERO inverse (inv_I = 0 is
	// how the catalog spells "this molecule does not rotate", i.e. infinite
	// inertia) stays finite: the mean then equals the non-rotating payload's
	// own (zero) alpha, which is exactly the intended physics.
	__device__ __forceinline__
	float mech_sigma_mix(const float xa, const float xb,
	                     const float inv_a, const float inv_b)
	{
		const float denom = inv_a + inv_b;
		if (!(denom > 0.0f)) return 0.0f;   // both infinite-inertia: no motion
		return (inv_b * xa + inv_a * xb) / denom;
	}

	// Integrator clamp REPLICA (acceleration_helpers.cuh clamp_acceleration
	// minus the log sink — this kernel has no gpu_log and the value is used
	// for MEASUREMENT only, never written back). Needed so the booked drive
	// work uses the v_new the integrator will actually produce.
	__device__ __forceinline__ float2 mech_clamp_accel(float2 a)
	{
		using namespace core::config::physics;
		if (!isfinite(a.x) || !isfinite(a.y)) return make_float2(0.0f, 0.0f);
		const float sq = a.x * a.x + a.y * a.y;
		if (sq <= MAX_ACCELERATION_PER_STEP_SQ) return a;
		const float inv = rsqrtf(sq);
		return make_float2(a.x * inv * MAX_ACCELERATION_PER_STEP,
		                   a.y * inv * MAX_ACCELERATION_PER_STEP);
	}

	// Sigma mass / inertia of the body: the sum over EXISTING payloads
	// (design §4). A zero inverse means "no such motion" and contributes 0.
	__device__ __forceinline__ float mech_sigma_from_inverse(const float inv)
	{
		return (inv > 0.0f) ? (1.0f / inv) : 0.0f;
	}

	__global__ void mech_body_resolve_kernel(
		const MechTickInput in,
		const data_set::DomainAccessor front,
		const data_set::DomainAccessor back,
		const data_set::DomainWorkspaceAccessor ws_front,
		const data_set::DomainWorkspaceAccessor ws_back,
		const data_set::LookupTables lookups,
		const uint32_t anchor_front,
		const uint32_t anchor_back)
	{
		const int i = blockIdx.x * blockDim.x + threadIdx.x;
		if (i >= core::config::mech::MAX_BODIES) return;
		MechBodyGpu* body = &in.registry[i];
		if (body->state != MECH_BODY_ALIVE || body->tracked_id == 0) return;

		// Payload addressing from the tracked table (design §3): inside the
		// narrow loop both layers' preps have run, so an ALIVE body's entries
		// are fresh; the staleness guard is defense-in-depth (a DORMANT/DYING
		// body never reaches here ALIVE after the finalize refresh).
		data_set::Domain* dom[2] = { nullptr, nullptr };
		int slot[2] = { 0, 0 };
		int dom_idx[2] = { -1, -1 };
		for (int L = 0; L < 2; ++L) {
			if (!mech_has_payload(*body, L)) continue;
			const tracking::TrackedEntry e = in.entries[L][body->tracked_id];
			if (e.epoch != ((L == 0) ? anchor_front : anchor_back)) return;
			dom[L] = (L == 0) ? front.get_domain(e.domain_idx)
			                  : back.get_domain(e.domain_idx);
			if (dom[L] == nullptr) return;
			slot[L] = e.slot;
			dom_idx[L] = e.domain_idx;
		}
		if (dom[0] == nullptr && dom[1] == nullptr) return;   // pure aperture body

		// --- 1. Free-DOF dynamics ------------------------------------------
		data_set::accel_accum_t qx = 0, qy = 0, qw = 0;
		if (dom[0] != nullptr && dom[1] != nullptr) {
			const int hf = slot[0];
			const int hb = slot[1];
			const data_set::accel_accum_t qxf = dom[0]->molecules.acceleration_x[hf];
			const data_set::accel_accum_t qxb = dom[1]->molecules.acceleration_x[hb];
			const data_set::accel_accum_t qyf = dom[0]->molecules.acceleration_y[hf];
			const data_set::accel_accum_t qyb = dom[1]->molecules.acceleration_y[hb];
			const data_set::accel_accum_t qwf = dom[0]->molecules.angular_acceleration[hf];
			const data_set::accel_accum_t qwb = dom[1]->molecules.angular_acceleration[hb];

			if (body->twin[0].type_id == body->twin[1].type_id) {
				// Equal types = equal masses and inertias: the Sigma mean is
				// the arithmetic mean, exact as an integer shift (arithmetic,
				// floor rounding — deterministic and order-free).
				qx = (qxf + qxb) >> 1;
				qy = (qyf + qyb) >> 1;
				qw = (qwf + qwb) >> 1;
			} else {
				const float inv_mf = lookups.catalog.inv_mass_of(body->twin[0].type_id);
				const float inv_mb = lookups.catalog.inv_mass_of(body->twin[1].type_id);
				const float inv_if = lookups.catalog.inv_moi_of(body->twin[0].type_id);
				const float inv_ib = lookups.catalog.inv_moi_of(body->twin[1].type_id);
				const float2 af = decode_accel(make_int2(qxf, qyf));
				const float2 ab = decode_accel(make_int2(qxb, qyb));
				const int2 q = encode_accel(make_float2(
					mech_sigma_mix(af.x, ab.x, inv_mf, inv_mb),
					mech_sigma_mix(af.y, ab.y, inv_mf, inv_mb)));
				qx = q.x;
				qy = q.y;
				qw = encode_ang_accel(mech_sigma_mix(
					decode_ang_accel(qwf), decode_ang_accel(qwb), inv_if, inv_ib));
			}
		} else {
			// Single payload: its own accumulated dynamics stand (an empty
			// payload contributes zero mass — no special case, design §4).
			const int L = (dom[0] != nullptr) ? 0 : 1;
			const int h = slot[L];
			qx = dom[L]->molecules.acceleration_x[h];
			qy = dom[L]->molecules.acceleration_y[h];
			qw = dom[L]->molecules.angular_acceleration[h];
		}

		// --- 1b. Drive regulator (design §6) -------------------------------
		// ONE regulator per body on ONE FREE degree of freedom, in
		// generalized-velocity form: F = c*(v* - v), tau = c*(omega* - omega).
		// The body-level acceleration is the force over the SIGMA mass /
		// inertia, so every payload receives the same increment and the
		// composite accelerates as one object of mass Sigma_m.
		const int L0 = (dom[0] != nullptr) ? 0 : 1;
		const MechDrive drive = body->drive;
		const uint32_t mask = body->anchor_mask;
		float drive_force = 0.0f;    // F (linear dof) or tau (THETA), for the ledger
		const bool drive_on = (drive.dof != MECH_DRIVE_NONE) && (drive.gain != 0.0f)
			&& (((drive.dof == MECH_DRIVE_X)     && (mask & MECH_ANCHOR_X)     == 0u)
			 || ((drive.dof == MECH_DRIVE_Y)     && (mask & MECH_ANCHOR_Y)     == 0u)
			 || ((drive.dof == MECH_DRIVE_THETA) && (mask & MECH_ANCHOR_THETA) == 0u));
		if (drive_on) {
			float sigma_m = 0.0f;
			float sigma_i = 0.0f;
			for (int L = 0; L < 2; ++L) {
				if (dom[L] == nullptr) continue;
				const int t = body->twin[L].type_id;
				sigma_m += mech_sigma_from_inverse(
					lookups.catalog.inv_mass_of(t));
				sigma_i += mech_sigma_from_inverse(
					lookups.catalog.inv_moi_of(t));
			}
			if (drive.dof == MECH_DRIVE_THETA) {
				if (sigma_i > 0.0f) {
					const float w_cur = dom[L0]->molecules.angular_velocity[slot[L0]].to_float();
					drive_force = drive.gain * (drive.target - w_cur);
					qw += encode_ang_accel(drive_force / sigma_i);
				}
			} else if (sigma_m > 0.0f) {
				const float2 v_cur = dom[L0]->molecules.velocity[slot[L0]];
				const float v = (drive.dof == MECH_DRIVE_X) ? v_cur.x : v_cur.y;
				drive_force = drive.gain * (drive.target - v);
				const float a = drive_force / sigma_m;
				const int2 q = (drive.dof == MECH_DRIVE_X)
					? encode_accel(make_float2(a, 0.0f))
					: encode_accel(make_float2(0.0f, a));
				qx += q.x;
				qy += q.y;
			}
		}

		// --- 2. Anchor constraints (per component) -------------------------
		if ((mask & MECH_ANCHOR_LINEAR) != 0) {
			const float2 g = lookups.physics_constants.ptr->get_gravity();
			const int2 qg = encode_accel(make_float2(-g.x, -g.y));
			if ((mask & MECH_ANCHOR_X) != 0) qx = qg.x;
			if ((mask & MECH_ANCHOR_Y) != 0) qy = qg.y;
		}
		if ((mask & MECH_ANCHOR_THETA) != 0) qw = 0;

		// --- 2b. Ledger: the drive work of THIS sub-step (design §6 / the
		// thermostat door precedent). Booked ONCE per body, into the FIRST
		// payload's domain — the inter-layer transfer of the coupling itself
		// is already fingerprinted WFLAG_MECH, and the meter sums the layers.
		//
		// FORM: dE = F_drive * (v_old + v_new)/2 * dt, the MIDPOINT velocity
		// of the kick the integrator is about to perform. That is the exact
		// leapfrog identity — dKE = ½m(v1² − v0²) = F_total * (v0+v1)/2 * dt —
		// so the drive's SHARE separates exactly from every other force, and
		// a spin-up ramp closes without a systematic residual (the naive
		// F*v_new*dt overstates each step by F²dt²/2m).
		// v_new replicates the integrator: accumulators decoded, clamped with
		// its rule, plus gravity on the linear path. CAVEAT (documented; gate
		// scenes stay clear of it): the integrator's VELOCITY caps are NOT
		// replicated, so a booking taken while a payload saturates
		// VELOCITY_LIMIT overstates the work.
		if (drive_on && drive_force != 0.0f) {
			const data_set::DomainWorkspaceAccessor& ws = (L0 == 0) ? ws_front : ws_back;
			if (ws.workspace(dom_idx[L0])->measurement.flow_on != 0u) {
				const float dt = core::config::base::TIME_STEP;
				float de = 0.0f;
				if (drive.dof == MECH_DRIVE_THETA) {
					const float w0 = dom[L0]->molecules.angular_velocity[slot[L0]].to_float();
					const float w1 = w0 + clamp_angular_acceleration(decode_ang_accel(qw)) * dt;
					de = drive_force * 0.5f * (w0 + w1) * dt;
				} else {
					const float2 g = lookups.physics_constants.ptr->get_gravity();
					const float2 a = mech_clamp_accel(decode_accel(make_int2(qx, qy)));
					const float2 v0 = dom[L0]->molecules.velocity[slot[L0]];
					const float v_old = (drive.dof == MECH_DRIVE_X) ? v0.x : v0.y;
					const float v_new = (drive.dof == MECH_DRIVE_X)
						? (v0.x + (a.x + g.x) * dt)
						: (v0.y + (a.y + g.y) * dt);
					de = drive_force * 0.5f * (v_old + v_new) * dt;
				}
				data_set::meter_book_flow(&dom[L0]->meter_w_mech, de);
			}
		}

		// --- 3. One value, every payload -----------------------------------
		for (int L = 0; L < 2; ++L) {
			if (dom[L] == nullptr) continue;
			const int h = slot[L];
			dom[L]->molecules.acceleration_x[h] = qx;
			dom[L]->molecules.acceleration_y[h] = qy;
			dom[L]->molecules.angular_acceleration[h] = qw;
			if ((mask & MECH_ANCHOR_LINEAR) != 0) {
				float2 v = dom[L]->molecules.velocity[h];
				float2 p = dom[L]->molecules.position[h];
				if ((mask & MECH_ANCHOR_X) != 0) {
					v.x = 0.0f;
					p.x = body->twin[L].pose_position.x;
				}
				if ((mask & MECH_ANCHOR_Y) != 0) {
					v.y = 0.0f;
					p.y = body->twin[L].pose_position.y;
				}
				dom[L]->molecules.velocity[h] = v;
				dom[L]->molecules.position[h] = p;
			}
			if ((mask & MECH_ANCHOR_THETA) != 0) {
				dom[L]->molecules.angular_velocity[h] = data_set::ang_vel_t(0.0f);
				dom[L]->molecules.orientation[h].set_raw(body->twin[L].pose_orientation);
			}
		}
	}

	struct BodyResolveLaunch {
		static void execute(const MechTickInput& in,
		                    const data_set::DomainAccessor& front,
		                    const data_set::DomainAccessor& back,
		                    const data_set::DomainWorkspaceAccessor& ws_front,
		                    const data_set::DomainWorkspaceAccessor& ws_back,
		                    const data_set::LookupTables& lookups,
		                    const uint32_t anchor_front,
		                    const uint32_t anchor_back,
		                    cudaStream_t stream)
		{
			if (in.body_count <= 0) return;
			const int blocks = (core::config::mech::MAX_BODIES + MECH_RESOLVE_BLOCK - 1)
				/ MECH_RESOLVE_BLOCK;
			mech_body_resolve_kernel<<<blocks, MECH_RESOLVE_BLOCK, 0, stream>>>(
				in, front, back, ws_front, ws_back, lookups, anchor_front, anchor_back);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
