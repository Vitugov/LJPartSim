#pragma once

#include <cuda_runtime.h>
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "data_set/structures/domains_particle_offset.h"
#include "core/log/gpu_log_entry.h"
#include "physics/helpers/palette_shared.cuh"


namespace particle_craft::physics_engine::lj::preparation {

	// ========================================================================
	// LJ site geometry — THE single definition of the
	// fetch -> rotate -> offset -> absolute-position chain that the LJ prep
	// kernels (histograms, scatter, update-positions) used to copy-paste.
	// Any future change to molecule pose handling (e.g. an orientation
	// re-quantization) lands HERE once.
	//
	// The float operation ORDER is kept exactly as in the historical copies
	// (rotate first, then translate) — they were bit-identical and the
	// self-variance harness depends on it.
	// ========================================================================

	// Per-molecule half of the site transform, staged once per molecule.
	struct MoleculePose {
		float2 offset_position;   // molecule position shifted into this domain's frame
		float2 cos_sin;           // orientation (cos, sin)
		uint16_t mol_type;        // the window PALETTE slot of the molecule type (type_palette.h)
	};

	// Phantom window slot: a direction with no neighbour, or a null source
	// domain (mol-window table desync / stale neighbor index). ONE criterion
	// for all consumers; the logging policy stays per-kernel.
	__device__ __forceinline__
	bool is_phantom_slot(const igw::DomainNeighbors& neighbors, const uint8_t domain_direction,
	                     const data_set::Domain* source_domain)
	{
		return !neighbors.has_neighbor[domain_direction] || source_domain == nullptr;
	}

	// Parking position for a phantom slot that already OWNS a spatial slot
	// (update-positions' defensive branch). Historically (0,0) — a VALID
	// domain-corner position: a stale site parked there sat inside a real
	// chunk region and could feed plausible-wrong distances. Park at the
	// lj_pos_t encoding minimum instead: OUTSIDE the window bounds (any
	// is_outside / chunk validation rejects it) and as far from live content
	// as the quantization allows.
	__device__ __forceinline__
	data_set::lj_pos_t phantom_park_position()
	{
		return data_set::lj_pos_t(make_float2(data_set::LJ_POS_LEFT, data_set::LJ_POS_BOTTOM));
	}

	// Fetch the molecule data from its source domain and stage the
	// per-molecule transform half (direction offset + cos/sin).
	__device__ __forceinline__
	MoleculePose fetch_molecule_pose(const data_set::Domain* source_domain, const uint16_t mol_local_idx,
	                                 const uint8_t domain_direction, const uint16_t palette_slot)
	{
		const float2 mol_position = source_domain->molecules.position[mol_local_idx];
		const data_set::orient_t mol_orientation = source_domain->molecules.orientation[mol_local_idx];

		MoleculePose pose;
		// The type arrives as the PALETTE slot (the ref's extra byte / the
		// window's win_mol_pal), never read from Domain here.
		pose.mol_type = palette_slot;
		pose.cos_sin = mol_orientation.cos_sin();
		pose.offset_position = core::operations::offset::offset_position(mol_position, domain_direction);
		return pose;
	}

	// Absolute position of one LJ site: rotate the site's relative offset by
	// the molecule orientation, then translate by the offset molecule position.
	__device__ __forceinline__
	float2 lj_site_position(const MoleculePose& pose, const float2 rel_pos)
	{
		const float2 rotated_pos = make_float2(
			rel_pos.x * pose.cos_sin.x - rel_pos.y * pose.cos_sin.y,
			rel_pos.x * pose.cos_sin.y + rel_pos.y * pose.cos_sin.x
		);
		return make_float2(
			pose.offset_position.x + rotated_pos.x,
			pose.offset_position.y + rotated_pos.y
		);
	}

	// ========================================================================
	// One window slot -> quantized site position: the FULL per-slot chain
	// (has_neighbor gate -> null gate -> phantom park + log, or
	// fetch pose -> rel-pos lookup -> rotate/translate -> quantize).
	// THE single definition shared by UpdateLJPositionsOperation (prep + the
	// split narrow loop) and the fused LJInteractionOperationT<true> stage 1b.
	// Both callers preload the per-direction domain pointers into shared
	// (sh_domains = get_domain(neighbor_indices[dir]) for dir < COUNT); entries
	// for absent directions may be stale/null and are never dereferenced --
	// has_neighbor is the primary gate, the null check the secondary one.
	// ========================================================================
	// RAW (unquantized) variant — the bond-world force kernel stages THIS
	// (2026-08-01, the drift-pump necropsy, tools/bond_pump_necropsy.py):
	// quantizing positions to the int16 window grid before EVERY force
	// evaluation makes the force field piecewise-constant, which is
	// NON-CONSERVATIVE for coupled DOF (curl at cell boundaries) — a cold
	// bonded lattice self-pumps ∝ (ε·ᾱ)² from the grid seed alone (an
	// isolated pair is 1D and stays conservative — measured). float32
	// positions have no grid (effective step = ulp ≤ 7.6e-6 vs q = 1.8e-3;
	// the pump goes as ~q^1.7 → suppressed ≥×10^4, below the honest
	// leapfrog floor). float2 is NEVER written to global memory — shared
	// staging only. The quantized wrapper below stays for the plain LJI and
	// the prep kernels (bit-exact legacy + vis/pack formats).
	__device__ __forceinline__
	float2 window_slot_position_raw(
		const KernelDataSet& data, const int domain_idx,
		const igw::DomainNeighbors& neighbors,
		const data_set::mol_lj_ref lj_site_ref,
		data_set::Domain* const* sh_domains,
		const palette::PalSitesShared* sh_sites,
		const data_set::TypePalette* ws_palette)
	{
		const uint8_t domain_direction = lj_site_ref.get_domain_dir();
		const data_set::Domain* source_domain =
			neighbors.has_neighbor[domain_direction] ? sh_domains[domain_direction] : nullptr;
		if (source_domain == nullptr) {
			data.gpu_log.push_fields(core::log::NULL_SRC_DOMAIN_UPDATE_LJ,
				data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
				static_cast<uint32_t>(neighbors.neighbor_indices[domain_direction]),
				static_cast<uint32_t>(domain_direction),
				static_cast<uint32_t>(lj_site_ref.get_mol_idx()));
			return make_float2(data_set::LJ_POS_LEFT, data_set::LJ_POS_BOTTOM);
		}

		// The ref's extra byte is the palette slot (plan step 3); the site row
		// is read two-tier (shared prefix / workspace tail).
		const MoleculePose pose = fetch_molecule_pose(
			source_domain, lj_site_ref.get_mol_idx(), domain_direction,
			lj_site_ref.get_additional_data());
		const float2 rel_pos = sh_sites->rel_pos(ws_palette,
			sh_sites->row(pose.mol_type, lj_site_ref.get_lj_id())).to_float2();
		return lj_site_position(pose, rel_pos);
	}

	__device__ __forceinline__
	data_set::lj_pos_t window_slot_position(
		const KernelDataSet& data, const int domain_idx,
		const igw::DomainNeighbors& neighbors,
		const data_set::mol_lj_ref lj_site_ref,
		data_set::Domain* const* sh_domains,
		const palette::PalSitesShared* sh_sites,
		const data_set::TypePalette* ws_palette)
	{
		// The raw park value quantizes to phantom_park_position() exactly —
		// one source of truth, the plain path stays bit-identical.
		return data_set::lj_pos_t(window_slot_position_raw(
			data, domain_idx, neighbors, lj_site_ref, sh_domains, sh_sites, ws_palette));
	}
}
