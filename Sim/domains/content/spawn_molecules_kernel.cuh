#pragma once

#include <cuda_runtime.h>
#include "domains/content/content_import.h"
#include "physics/helpers/frozen_skin.cuh"
#include "physics/bond/bond_birth_guard.cuh"
#include "data_set/structures/bond_catalog.h"   // S1: bond_tag write (bond worlds)


namespace particle_craft::domains_management::content
{
	// ============================================================================
	// Kernel for placing molecules into domains.
	// One thread = one molecule. The data is already validated on the CPU.
	// Uses atomicAdd for safe incrementing of molecules_count.
	// ============================================================================
	__global__ void spawn_molecules_kernel(
		const data_set::SpawnBuffer spawn_buffer,
		data_set::DomainAccessor accessor,
		const igw::DomainNeighbors* domains_neighbors,
		const int domains_count,
		const core::log::GpuLogBufferDesc gpu_log,
		const int mature)   // S2: bonded batches are born MATURE (no intro-λ)
	{
		const int idx = blockIdx.x * blockDim.x + threadIdx.x;
		if (idx >= spawn_buffer.count) return;

		const int domain_idx = spawn_buffer.domain_index[idx];
		if (domain_idx < 0 || domain_idx >= domains_count) return;

		Domain* domain = accessor.get_domain(domain_idx);
		if (domain == nullptr) return;

		// Frozen-skin filtering (7b) moved HOST-SIDE (DomainContentEditor):
		// the deterministic slot scheme (count + ordinal) cannot tolerate a
		// GPU-side drop — it would leave a zero-initialized phantom in the
		// reserved slot. The editor rejects skin requests before ordinals are
		// assigned, against the same active set this kernel runs on (both
		// execute inside one owner iteration — no rebuild in between).
		const float2 position = make_float2(spawn_buffer.localX[idx], spawn_buffer.localY[idx]);

		// Deterministic slot: base count + the CPU-computed per-domain ordinal
		// (an atomicAdd draw shuffled slots between runs and broke reaction-
		// identity reproducibility, F13-R9). Counts are advanced afterwards by
		// spawn_count_update_kernel; overflow drops the ordinal tail.
		const int mol_idx = static_cast<int>(domain->molecules_count)
			+ spawn_buffer.ordinal[idx];
		if (mol_idx >= DomOps::Cfg::MOLECULES_LIMIT) {
			return;
		}

		// Write the molecule data
		domain->molecules.position[mol_idx] = position;

		domain->molecules.velocity[mol_idx] = make_float2(
			spawn_buffer.velocityX[idx],
			spawn_buffer.velocityY[idx]);

		domain->molecules.orientation[mol_idx] = data_set::orient_t(spawn_buffer.orientation[idx]);
		domain->molecules.angular_velocity[mol_idx] = data_set::ang_vel_t(spawn_buffer.angularVelocity[idx]);

		domain->molecules.molecule_type_id[mol_idx] =
			data_set::MolType::from_index(spawn_buffer.moleculeTypeId[idx]);

		// New columns (stale-slot hygiene): trackedId is 0 for every producer
		// except the mech twin spawn, which delivers the pair id here — the
		// next prep publishes the table entry (design §3).
		domain->molecules.tracked_id[mol_idx] = spawn_buffer.trackedId[idx];

		// S1 (solid authoring): a fresh birth tag for EVERY spawn in a bond
		// world — spawned matter is first-class bondable (owner decision B2;
		// also the О9 prerequisite for welding mech payloads). The tag is
		// HOST-computed (spawn_birth_tag) and shipped in the buffer. ONLY the
		// tag is written: liq stays на the canonical zero tail (the lazy birth
		// rule e_int==0 initializes the anchor in the first bake), and the
		// mappings/rows are rebuilt wholesale by the next consolidation
		// scatter. Plain worlds: zero writes (bit-exact dormancy).
		if (accessor.m_bond_off != 0u) {
			accessor.bond_catalog(domain_idx)->bond_tag[mol_idx] =
				spawn_buffer.bondTag[idx];
		}
		// The liq₈ lazy birth rule (spec §7.3) RELIES on this zero: a birth
		// with e_int > 0 in a bond world would mint a phantom melt credit.
		// If spawn-with-temperature ever lands, route the value through
		// birth_e — the tripwire below is the enforcement (Ф′3).
		const data_set::e_int_t birth_e = 0;
		domain->molecules.e_int[mol_idx] = birth_e;
		physics_engine::bond::bond_birth_guard(gpu_log, accessor.m_bond_off,
			domain_idx, mol_idx, birth_e,
			physics_engine::bond::BOND_BIRTH_SITE_SPAWN);

		// λ-lifecycle (F13 §5 item 4): content-edit spawns start at intro-λ —
		// the pair combination min(λᵢ,λⱼ) softly introduces the newcomer over
		// the ramp ("Spawn 50k" overlap softening for free). Also fixes the
		// latent stale-λ hole: this slot may retain a dead molecule's λ.
		// S2: a BONDED batch is born MATURE (default lambda_t == index 1.0) —
		// the "bonded => mature" invariant holds by construction, and the
		// relaxed body needs no shock softening (forces are zero at r_e).
		{
			data_set::lambda_t lam{};
			if (mature == 0) lam.start_counter();
			domain->molecules.lambda[mol_idx] = lam;
		}

		// Zero out the accelerations for the new molecule
		domain->molecules.acceleration_x[mol_idx] = 0;
		domain->molecules.acceleration_y[mol_idx] = 0;
		domain->molecules.angular_acceleration[mol_idx] = 0;
	}

	// ============================================================================
	// S2 pre-flight for BONDED batches (one block per touched domain): the
	// device-only capacities the host cannot see — the molecule pool and the
	// bond-row space. tail = max over residents of (row start + length): the
	// row layout is PACKED in slot order after every consolidation scatter,
	// but bondless spawns since then hold {0,0} spans — the max (not the last
	// molecule's span) is robust to any history. Outputs per entry:
	// {ok (0/1), row tail}; the owner reads them back synchronously (cold
	// path) and refuses the WHOLE batch on any !ok (atomicity).
	// ============================================================================
	__global__ void spawn_bond_preflight_kernel(
		const int2* domain_adds,          // x = active slot, y = requested adds
		const int* batch_rows,            // rows the batch wants in this domain
		const int entries,
		data_set::DomainAccessor accessor,
		const int domains_count,
		int2* out)                        // {ok, tail} per entry
	{
		const int e = blockIdx.x;
		if (e >= entries) return;
		const int domain_idx = domain_adds[e].x;
		__shared__ int sh_tail;
		if (threadIdx.x == 0) sh_tail = 0;
		__syncthreads();
		if (domain_idx < 0 || domain_idx >= domains_count) {
			if (threadIdx.x == 0) out[e] = make_int2(0, 0);
			return;
		}
		Domain* domain = accessor.get_domain(domain_idx);
		const data_set::BondCatalog* catalog = accessor.bond_catalog(domain_idx);
		const int count = static_cast<int>(domain->molecules_count);
		int local_tail = 0;
		for (int i = threadIdx.x; i < count; i += blockDim.x) {
			const data_set::Chunk span = catalog->mol_to_sites[i];
			const int end = static_cast<int>(span.start) + static_cast<int>(span.length);
			if (end > local_tail) local_tail = end;
		}
		atomicMax(&sh_tail, local_tail);
		__syncthreads();
		if (threadIdx.x == 0) {
			const bool pool_ok = count + domain_adds[e].y <= DomOps::Cfg::MOLECULES_LIMIT;
			const bool rows_ok = sh_tail + batch_rows[e]
				<= data_set::BondCatalog::SITE_ROWS;
			out[e] = make_int2((pool_ok && rows_ok) ? 1 : 0, sh_tail);
		}
	}

	// ============================================================================
	// S2 bond-row stamp for BONDED batches (one block per touched domain,
	// thread 0 serial — the batch per domain is small and the writes must be
	// deterministic). Runs AFTER spawn_molecules_kernel and BEFORE
	// spawn_count_update_kernel (slots = count + ordinal, same formula).
	// Writes the OLD-layout planes the next consolidation scatter will carry:
	// mol_to_sites / site_to_mol / partner rows (records pre-sorted by
	// (v, site, partner_tag) host-side — the canonical row order).
	// ============================================================================
	__global__ void spawn_bonds_kernel(
		const data_set::SpawnBuffer spawn_buffer,
		const data_set::SpawnBondRecord* records,
		const int record_count,
		const int2* domain_adds,
		const int2* preflight,            // {ok, tail} per entry
		const int entries,
		data_set::DomainAccessor accessor,
		const int domains_count)
	{
		const int e = blockIdx.x;
		if (e >= entries || threadIdx.x != 0) return;
		const int domain_idx = domain_adds[e].x;
		if (domain_idx < 0 || domain_idx >= domains_count) return;
		Domain* domain = accessor.get_domain(domain_idx);
		data_set::BondCatalog* catalog = accessor.bond_catalog(domain_idx);
		const int base_count = static_cast<int>(domain->molecules_count);
		const int tail = preflight[e].y;

		// Mappings for every batch molecule of this domain.
		for (int v = 0; v < spawn_buffer.count; ++v) {
			if (spawn_buffer.domain_index[v] != domain_idx) continue;
			const int slot = base_count + spawn_buffer.ordinal[v];
			const int row0 = tail + spawn_buffer.bondRowOffset[v];
			const int sites = spawn_buffer.bondSiteCount[v];
			catalog->mol_to_sites[slot] = data_set::Chunk{
				static_cast<uint16_t>(row0), static_cast<uint16_t>(sites) };
			for (int k = 0; k < sites; ++k) {
				catalog->site_to_mol[row0 + k] = data_set::Chunk{
					static_cast<uint16_t>(slot), static_cast<uint16_t>(k) };
			}
		}
		// Partner rows: records are sorted by (v, site, tag) — walk runs.
		int r = 0;
		while (r < record_count) {
			const int v = records[r].v;
			const int site = records[r].site;
			int run = r + 1;
			while (run < record_count &&
			       records[run].v == v && records[run].site == site) ++run;
			if (spawn_buffer.domain_index[v] == domain_idx) {
				const int row = tail + spawn_buffer.bondRowOffset[v] + site;
				const int cnt = run - r;
				catalog->partner_count[row] = static_cast<uint8_t>(cnt);
				for (int a = 0; a < cnt; ++a) {
					catalog->partner_tag[row][a] = records[r + a].partner_tag;
					catalog->partner_ord[row][a] = records[r + a].partner_ord;
				}
			}
			r = run;
		}
	}

	// ============================================================================
	// Second pass of the deterministic spawn: advance each touched domain's
	// molecule count by its batch size (clamped to the limit). One thread per
	// (domain slot, added count) entry; runs after spawn_molecules_kernel on
	// the same stream.
	// ============================================================================
	__global__ void spawn_count_update_kernel(
		const int2* domain_adds,          // x = active slot, y = requested adds
		const int entries,
		data_set::DomainAccessor accessor,
		const int domains_count)
	{
		const int i = blockIdx.x * blockDim.x + threadIdx.x;
		if (i >= entries) return;
		const int domain_idx = domain_adds[i].x;
		if (domain_idx < 0 || domain_idx >= domains_count) return;
		Domain* domain = accessor.get_domain(domain_idx);
		if (domain == nullptr) return;
		const int limit = DomOps::Cfg::MOLECULES_LIMIT;
		int next = static_cast<int>(domain->molecules_count) + domain_adds[i].y;
		if (next > limit) next = limit;
		domain->molecules_count = static_cast<uint32_t>(next);
	}
}
