#include "domains/worldgen/bond_lattice_fill_strategy.h"
#include "domains/worldgen/uniform_domain_particle_filler.h"
#include "data_set/structures/domain.h"
#include "data_set/structures/bond_catalog.h"
#include "physics/bond/bond_birth_tag.cuh"
#include "gcore/cuda_error_check.h"
#include <stdexcept>
#include <string>
#include <vector>


namespace particle_craft::domains_management::storage
{
	namespace
	{
		struct BondStampParams {
			int      n;              // molecules per domain (lattice count)
			int      w;              // lattice width (adjacency)
			int      h;              // lattice height (row count — hex adjacency)
			int      sites;          // LJ sites of the fill type
			uint32_t bond_off;       // BondCatalog offset in the content block
			unsigned seed;
			int      lattice_bonds;  // 0 = tags + mappings only (§C5 gas)
		};

		// The D2 birth-hash moved to the shared header (solid authoring S1):
		// physics/bond/bond_birth_tag.cuh — the runtime spawn mints tags with a
		// sibling recipe there. Same function VERBATIM — worldgen stays bit-exact.
		using physics_engine::bond::birth_tag;

		// Per first-created domain: tags + catalog mappings + static
		// lattice-neighbor bonds (HEXAGONAL graph, degree 6, both halves local;
		// site-0 <-> site-0, ordinals stay 0 = the template's zero bytes).
		// Records land SORTED by partner tag — the KD-1 canonical prefix.
		//
		// THE GRAPH MATCHES THE GEOMETRY (schema Б′, 2026-07-25). The filler is
		// a TRIANGULAR lattice: x = i·d (+ d/2 on EVEN rows), y = j·d·√3/2, so
		// each interior site has SIX neighbours at exactly d:
		//   same row      : (i−1, j), (i+1, j)                    Δx = ±d
		//   rows j±1      : Δy = ±d·√3/2 and Δx = ±d/2, i.e.
		//     EVEN j -> i' ∈ {i, i+1}      (row j±1 is odd,  x = i'·d)
		//     ODD  j -> i' ∈ {i−1, i}      (row j±1 is even, x = i'·d + d/2)
		//   r = d·√(1/4 + 3/4) = d ✓
		// The previous graph (degree <= 4: i±1 and idx±w) was a valid SUBGRAPH —
		// idx±w is a nearest neighbour at d too, thanks to the row shift — just
		// an incomplete one: 4 of the 6 contacts. Completing it to 6 is the
		// owner's requirement for a proper solid, NOT a fix for stretched
		// records (there were none).
		__global__ void stamp_bond_lattice_kernel(void** fronts,
			const int2* positions, const int count, const BondStampParams p)
		{
			const int d = blockIdx.x;
			if (d >= count) return;
			auto* catalog = reinterpret_cast<particle_craft::data_set::BondCatalog*>(
				static_cast<char*>(fronts[d]) + p.bond_off);
			const int2 dpos = positions[d];

			for (int idx = threadIdx.x; idx < p.n; idx += blockDim.x) {
				catalog->bond_tag[idx] = birth_tag(p.seed, dpos, idx);
				const int row0 = idx * p.sites;
				catalog->mol_to_sites[idx] = particle_craft::data_set::Chunk{
					static_cast<uint16_t>(row0), static_cast<uint16_t>(p.sites) };
				for (int k = 0; k < p.sites; ++k) {
					catalog->site_to_mol[row0 + k] = particle_craft::data_set::Chunk{
						static_cast<uint16_t>(idx), static_cast<uint16_t>(k) };
				}

				// The §C5 "bond-capable gas": tags + mappings only — the bond
				// planes keep the template's zero bytes (no records).
				if (p.lattice_bonds == 0) continue;

				// Hex neighbours by lattice index (the same idx -> (i, j) the
				// template filler used); h = row count, so bounds are exact.
				const int i = idx % p.w;
				const int j = idx / p.w;
				const int h = p.h;
				// The row-parity x-shift: EVEN rows carry +d/2 (the filler), so
				// the two off-row neighbours sit at i and i+1; ODD rows at i-1, i.
				const int lo = (j % 2 == 0) ? i : (i - 1);   // first off-row column
				uint32_t tags[6];
				int cnt = 0;
				if (i > 0)         tags[cnt++] = birth_tag(p.seed, dpos, idx - 1);
				if (i + 1 < p.w)   tags[cnt++] = birth_tag(p.seed, dpos, idx + 1);
				if (j > 0) {
					if (lo >= 0)        tags[cnt++] = birth_tag(p.seed, dpos, (j - 1) * p.w + lo);
					if (lo + 1 < p.w)   tags[cnt++] = birth_tag(p.seed, dpos, (j - 1) * p.w + lo + 1);
				}
				if (j + 1 < h) {
					if (lo >= 0)        tags[cnt++] = birth_tag(p.seed, dpos, (j + 1) * p.w + lo);
					if (lo + 1 < p.w)   tags[cnt++] = birth_tag(p.seed, dpos, (j + 1) * p.w + lo + 1);
				}

				// Canonical insertion sort (<= 6 elements) by partner tag.
				for (int a = 1; a < cnt; ++a) {
					const uint32_t v = tags[a];
					int b = a - 1;
					while (b >= 0 && tags[b] > v) { tags[b + 1] = tags[b]; --b; }
					tags[b + 1] = v;
				}

				catalog->partner_count[row0] = static_cast<uint8_t>(cnt);
				for (int a = 0; a < cnt; ++a) {
					catalog->partner_tag[row0][a] = tags[a];
					// partner_ord stays 0 (site 0) — the template's zero bytes.
				}
			}
		}
	}

	BondLatticeFillStrategy::BondLatticeFillStrategy(const Parameters& parameters,
		const substances::SubstancesData& substances_data,
		const uint32_t bond_catalog_offset)
		: params(parameters)
		, substances(substances_data)
		, bond_catalog_off(bond_catalog_offset)
	{
		if (bond_catalog_off == 0) {
			throw std::invalid_argument(
				"BondLatticeFillStrategy: the world is not bond-enabled "
				"(physicsSettings.bond.enabled == 0) — the bond fill scenario "
				"requires the bond catalog section");
		}
		// Catalog v3 (П1 corollary): static bonds on a never-freezing
		// substance is a contradictory scene declaration — loud reject.
		if (params.particleType < 0
			|| params.particleType >= substances.molecule_types_count
			|| !substances.molecule_types[params.particleType].bondable) {
			throw std::invalid_argument(
				"BondLatticeFillStrategy: fill type "
				+ std::to_string(params.particleType)
				+ " is not a bondable molecule (catalog v3 'bondable: true' "
				"with a melt_window is required for bond worldgen)");
		}
	}

	BondLatticeFillStrategy::~BondLatticeFillStrategy()
	{
		BondLatticeFillStrategy::free();
	}

	void BondLatticeFillStrategy::free()
	{
		if (d_fronts != nullptr) { cudaFree(d_fronts); d_fronts = nullptr; }
		if (d_positions != nullptr) { cudaFree(d_positions); d_positions = nullptr; }
		staging_capacity = 0;
	}

	void BondLatticeFillStrategy::prepare_template(
		void* d_back_template,
		void* d_front_template,
		size_t domain_block_size)
	{
		// Molecules: the plain uniform lattice (front layer only — bonds are
		// intra-layer, the storage tests run one layer). The bond section of
		// the template stays ZERO — tags/bonds are per-domain (world-position
		// hash) and land in generate_domains.
		core::shared::UniformFillStrategyParameters up{};
		up.particleType      = params.particleType;
		up.densityFactor     = params.densityFactor;
		up.temperatureFactor = params.temperatureFactor;
		up.seed              = params.seed;
		auto* front = static_cast<data_set::Domain*>(d_front_template);
		UniformDomainParticleFiller::fill_domain(front, up, substances);
	}

	void BondLatticeFillStrategy::generate_domains(
		const igw::storage::DomainSlot* slots,
		const int2* positions,
		int count,
		cudaStream_t stream)
	{
		if (count <= 0) return;

		// Lazy device staging (the genhook pattern; load thread, sync H2D is
		// fine — the kernel itself rides the load stream after the template
		// broadcast in FIFO order).
		if (count > staging_capacity) {
			free();
			CHECK_CUDA_ERROR(cudaMalloc(&d_fronts, count * sizeof(void*)));
			CHECK_CUDA_ERROR(cudaMalloc(&d_positions, count * sizeof(int2)));
			staging_capacity = count;
		}
		std::vector<void*> fronts(static_cast<size_t>(count));
		for (int i = 0; i < count; ++i) fronts[i] = slots[i].d_front;
		CHECK_CUDA_ERROR(cudaMemcpy(d_fronts, fronts.data(),
			count * sizeof(void*), cudaMemcpyHostToDevice));
		CHECK_CUDA_ERROR(cudaMemcpy(d_positions, positions,
			count * sizeof(int2), cudaMemcpyHostToDevice));

		// The SAME grid geometry the template fill used (public accessor).
		core::shared::UniformFillStrategyParameters up{};
		up.particleType      = params.particleType;
		up.densityFactor     = params.densityFactor;
		up.temperatureFactor = params.temperatureFactor;
		up.seed              = params.seed;
		const FillDomainParams grid =
			UniformDomainParticleFiller::calculate_fill_parameters(up, substances);

		BondStampParams p{};
		p.n        = grid.particles_count;
		p.w        = grid.particles_in_width;
		p.h        = grid.particles_in_height;
		p.sites    = substances.molecule_types[params.particleType].ljPotentials.count;
		p.bond_off = bond_catalog_off;
		p.seed     = params.seed;
		p.lattice_bonds = params.latticeBonds;

		constexpr int BS = 128;
		stamp_bond_lattice_kernel<<<count, BS, 0, stream>>>(
			d_fronts, d_positions, count, p);
		CHECK_CUDA_ERROR(cudaGetLastError());
	}
}
