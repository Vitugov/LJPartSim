#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include "core/configs/bond_wca_config.h"
#include "data_set/structures/bond_catalog.h"
#include "data_set/structures/bond_workspace.h"
#include "data_set/structures/domain_workspace_accessor.cuh"
#include "active/domain_neighbors.h"
#include "core/log/gpu_log_desc.cuh"
#include "gcore/cuda_error_check.h"

// ============================================================================
// The OBITUARY channel (solid authoring S3, design §7 amendment) — the unified
// death discipline for bonded molecules:
//
//   «У смерти один канал (leave_flags → штатный преп/скаттер) и одна
//    обязанность — опубликовать некролог; половинка партнёра живёт по правилу
//    трёх исходов: резолв → жива; промах словаря + тег в некрологах → дроп в
//    тот же апдейт; промах без некролога → сон.»
//
// Every death point (the KILLER — the only place that can tell a death from a
// transfer) appends the dying molecule's OWN tag to its domain's obituary
// list; the BondDeathDropPhase right after each ring consolidation walks the
// 9-neighbourhood lists (a bond is ≤ 2σ long — the partner is always within
// one domain of the death) and DROPS the surviving partners' half-records.
// The paging seam is untouched: a dictionary miss at the prune always sleeps.
//
// Lifecycle (вариант 1, owner 2026-07-28 — STRICTLY INTRA-UPDATE): the
// lists live only between a publisher and the NEXT consolidation's death
// drop inside the SAME begin_update / stage_update+finish_update half — the drop
// consumes them and its clear launch resets them. Nothing survives an
// update boundary: an active-set rebuild (any camera move), a save/load or
// a paused refresh can never see a pending list (the Settle-side drop runs
// inside begin_update, so even a paused refresh closes its own deaths).
// The former cross-boundary window («prune(N)..prune(N+1)») and the
// prune's obituary MISS-branch are RETIRED. The aux block is
// zero-initialized at allocation — the first drop reads honest empty lists.
//
// Determinism: consumption is a pure membership test (append ORDER is
// irrelevant); on overflow the domain's list is IGNORED (those partners
// sleep — a deterministic soft degradation independent of which tags won
// the append race) + the loud BOND_OBITUARY_CAP marker.
// Clients: rect removals, transit deaths (both scatters), mech removals,
// reaction deaths (part B); future — the cluster tunnel.
// ============================================================================

namespace particle_craft::physics_engine::bond
{
	// Publish the obituary of (domain_idx, mol): the DYING MOLECULE'S OWN
	// TAG goes on the domain's list — the death drop matches the surviving
	// partners' record tags against it, and a dead record tag is always the
	// DEAD side's own tag.
	//
	// ПЕРЕСМОТР (part B, 2026-07-28 — найдено тестом bondinherit D): the
	// original channel appended the dying molecule's PARTNER tags instead.
	// That works only for CLUSTER deaths (a rect removal kills bonded
	// neighbours, so every dead tag is published by its dead peers — the
	// solidauth E geometry) and leaves a LONE death (a reaction consuming
	// one lattice node, a welded mech payload) with permanent zombie
	// halves: nobody publishes the dead's own tag. Worse, a LIVING
	// partner's tag on the list was a latent FALSE-DROP hole (its own
	// same-update page-out would read as a death). The own-tag semantics
	// fixes both; the skip-degree-0 gate stays (a bondless death needs no
	// necrology).
	//
	// Legal ONLY while the catalog's OLD layout is intact (before the
	// consolidation scatter of the prep that kills the molecule) — every
	// death point satisfies this by construction.
	__device__ __forceinline__ void publish_obituaries(
		const data_set::DomainWorkspaceAccessor& workspaces,
		const data_set::DomainAccessor& accessor,
		const int domain_idx, const int mol,
		const core::log::GpuLogBufferDesc& gpu_log)
	{
		if (accessor.m_bond_off == 0u) return;
		const data_set::BondCatalog* catalog = accessor.bond_catalog(domain_idx);
		const data_set::Chunk span = catalog->mol_to_sites[mol];
		if (span.length == 0) return;
		bool has_partners = false;
		for (int k = 0; k < span.length && !has_partners; ++k) {
			has_partners = catalog->partner_count[span.start + k] != 0;
		}
		if (!has_partners) return;
		const uint32_t own_tag = catalog->bond_tag[mol];
		if (own_tag == 0u) return;
		data_set::BondWorkspace* ws = workspaces.bond(domain_idx);
		const int slot = atomicAdd(&ws->obituary_count, 1);
		if (slot < core::config::bondwca::BOND_OBITUARY_CAPACITY) {
			ws->obituary[slot] = own_tag;
		} else if (atomicExch(&ws->obituary_overflow, 1) == 0) {
			gpu_log.push_fields(core::log::BOND_OBITUARY_CAP,
				gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
				static_cast<uint32_t>(mol), own_tag, 0u);
		}
	}

	// Same-domain membership test (overflow => the whole list is ignored —
	// the deterministic degradation).
	__device__ __forceinline__ bool obituary_contains(
		const data_set::BondWorkspace* ws, const uint32_t tag)
	{
		if (ws->obituary_overflow != 0) return false;
		const int n = min(ws->obituary_count,
			core::config::bondwca::BOND_OBITUARY_CAPACITY);
		for (int i = 0; i < n; ++i) {
			if (ws->obituary[i] == tag) return true;
		}
		return false;
	}

	// The prune's MISS-branch lookup: the dead partner was within 2σ of this
	// domain's area — its death published into this domain OR one of its 8
	// neighbours.
	__device__ __forceinline__ bool obituary_lists_contain(
		const data_set::DomainWorkspaceAccessor& workspaces,
		const igw::DomainNeighbors& neighbors,
		const int domain_idx, const uint32_t tag)
	{
		if (obituary_contains(workspaces.bond(domain_idx), tag)) return true;
		for (int dir = 0; dir < igw::directions::COUNT; ++dir) {
			if (!neighbors.has_neighbor[dir]) continue;
			const int n_idx = neighbors.neighbor_indices[dir];
			if (n_idx < 0 || n_idx == domain_idx) continue;
			if (obituary_contains(workspaces.bond(n_idx), tag)) return true;
		}
		return false;
	}

	// Clear rider (one thread per domain): runs right after the prune APPLY —
	// the append window re-opens for the trailing prep and the next Settle.
	__global__ void bond_obituary_clear_kernel(
		const data_set::DomainWorkspaceAccessor workspaces,
		const int domains_count)
	{
		const int d = blockIdx.x * blockDim.x + threadIdx.x;
		if (d >= domains_count) return;
		data_set::BondWorkspace* ws = workspaces.bond(d);
		ws->obituary_count = 0;
		ws->obituary_overflow = 0;
	}

	struct BondObituaryClearLaunch {
		static void execute(const data_set::DomainWorkspaceAccessor& workspaces,
		                    const int domains_count, cudaStream_t stream)
		{
			if (domains_count <= 0) return;
			constexpr int BLOCK = 128;
			const int blocks = (domains_count + BLOCK - 1) / BLOCK;
			bond_obituary_clear_kernel<<<blocks, BLOCK, 0, stream>>>(
				workspaces, domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());
		}
	};
}
