#pragma once

#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include "visual/snapshot/snapshot.h"
#include "data_set/structures/domain.h"
#include "data_set/structures/domain_accessor.cuh"
#include "data_set/structures/domain_workspace.h"
#include "data_set/structures/domain_workspace_accessor.cuh"
#include "data_set/structures/lj_workspace.h"
#include "data_set/structures/bond_workspace.h"
#include "data_set/structures/bond_catalog.h"
#include "data_set/structures/lookup_tables.h"
#include "physics/lj/pairlist/pairlist_walk.cuh"
#include "physics/physics_aliases.h"
#include "core/common/block_prefix_scan.cuh"
#include "core/configs/domains_config.h"
#include "core/directions_operations.h"
#include "active/domain_neighbors.h"
#include "core/domain_offset.h"


// ============================================================================
//  Bond gather (docs/bond_render_plan.md §1/§3.1) — reads THIS update's bond
//  packs (BondWorkspace::pairlist, built by the fused resolve in the Stage /
//  StageView) at the snapshot point (Staged | Viewable) and writes one segment
//  per bond into the layer's flat segment array. Observer: reads workspace +
//  domain data, writes only snapshot arrays.
//
//  One segment per bond: both halves are resolved (each by the area owner of
//  its own site); the half whose key (absolute home-domain grid, molecule
//  slot, site rank) is SMALLER emits — viewer-independent, so it holds across
//  seams. A bond whose emitting domain is outside the viewed rect is lost at
//  the rect edge (the render margin keeps that off-screen).
//
//  Endpoints follow the display mode: Atoms = the two bonded sites' window
//  positions (the coordinates the Atoms particle gather copies), Molecules =
//  the two molecules' centres of mass. Both in the emitting domain's frame.
//
//  Launches per layer: COUNT (block per domain: the producer flag
//  has_packs = 0 -> exit; else a block scan over own sites, total ->
//  count[slot]; in Molecules mode also the multiplicity VOTE multi[slot]) ->
//  the slot prefix (the particle PrefixSumKernel) -> EMIT (the same walk;
//  write offset = prefix[slot] + the block-scan rank — deterministic, no
//  atomics), SPLIT into two launches routed by the vote: the LIGHT kernel
//  (strain only) serves the unvoted slots, the FULL kernel (strain +
//  multiplicity, Molecules mode only) the voted ones — so the multiplicity
//  code's register footprint never taxes a water-like or Atoms-mode slot
//  (docs/bond_multiplicity_perf_problem.md). Segments past the capacity are
//  dropped (the publisher logs it).
//
//  EMIT fills `packed` (snapshot.h bond_packing; docs/bond_render_plan.md
//  §9): the STRAIN of every bond (the bonded sites' window distance over σ_AB
//  — the physical bond, also in Molecules mode where the line runs COM to
//  COM) and, in Molecules mode only, the MULTIPLICITY (m, i) of the molecule
//  pair. Every bond of a pair is emitted by the same molecule (the key
//  compares molecules before ranks), but its sites may sit in different
//  domains' blocks — so (m, i) is derived without cross-block coordination:
//  m = the bonds of the emitting molecule whose partner is B (the warm pack
//  path for a molecule complete in its home block, the catalog fallback
//  otherwise — see the multiplicity section); i = the GEOMETRIC rank of this
//  bond among them — the signed perpendicular offset of the bond's site
//  midpoint from the COM axis (ties: (rank, ord)) — so a line is drawn on
//  the side where its bond really is (the strain colour lands on the right
//  line). A pair of single-site molecules exits at once — both types ride
//  the site refs.
// ============================================================================

namespace particle_craft::visual::bond_gather
{
	namespace dom_cfg = core::config::domains;

	static constexpr int BLOCK_SIZE = 256;

	// Everything one launch needs, by value (the snapshot-gather pattern).
	struct BondGatherInput {
		data_set::DomainWorkspaceAccessor workspace;   // the layer's workspaces (+ bond aux)
		data_set::DomainAccessor          accessor;    // the layer's domains (COM positions)
		igw::DomainNeighbors*             neighbors;   // slot-indexed 3x3 table
		igw::DomainOffsets**              domain_offsets;
		RectPod                           rect;
		SnapshotBondLayer                 layer;
		int                               domains_count;
		int                               slot_bound;   // viewed_count
		int                               capacity;     // segments in `layer.segments`
		int                               molecules_mode;   // 1 = COM endpoints, 0 = sites
		data_set::LookupTables            lookups;      // σ halves, site layouts, site counts (emit)
	};

	// The viewer-independent identity of one end of a bond.
	struct EndKey {
		int x, y;      // absolute grid of the molecule's HOME domain
		int mol;       // molecule slot there
		int rank;      // site rank inside the molecule
	};

	__device__ __forceinline__ bool key_less(const EndKey& p, const EndKey& q) {
		if (p.x != q.x) return p.x < q.x;
		if (p.y != q.y) return p.y < q.y;
		if (p.mol != q.mol) return p.mol < q.mol;
		return p.rank < q.rank;
	}

	// Per-block context: the domain's window data, the 3x3 grids and (for the
	// COM endpoints) the 3x3 domain pointers — shared, filled once per block.
	struct BlockCtx {
		const data_set::LJWorkspace*        lj;
		const data_set::BondWorkspace*      bw;
		const int2*                         grids;     // [directions::COUNT] absolute offsets
		const data_set::Domain* const*      domains;   // [directions::COUNT] (molecules mode)
		const data_set::BondCatalog* const* catalogs;  // [directions::COUNT] (molecules mode)
		int                                 total_win_lj;
		int                                 molecules_mode;
	};

	// The two ends of one emitted bond, as the walk sees them.
	struct BondEnds {
		uint16_t                  own_win;   // own site (window index)
		uint16_t                  p_win;     // partner site (window index)
		data_set::mol_scatter_ref own_ref;
		data_set::mol_lj_ref      p_ref;
		float2                    a;         // drawn ends (sites | COMs), emitting frame
		float2                    b;
	};

	__device__ __forceinline__ EndKey key_of(const BlockCtx& c, const data_set::mol_ref ref, const int rank) {
		const int2 g = c.grids[ref.get_domain_dir()];
		return EndKey{ g.x, g.y, static_cast<int>(ref.get_mol_idx()), rank };
	}

	// The molecule's COM in the emitting domain's frame (nullptr domain -> false).
	__device__ __forceinline__ bool com_of(const BlockCtx& c, const data_set::mol_ref ref, float2& out) {
		const uint8_t dir = ref.get_domain_dir();
		const data_set::Domain* d = c.domains[dir];
		if (d == nullptr) return false;
		const float2 p = d->molecules.position[ref.get_mol_idx()];
		const char2 v = igw::directions::vec_from_idx(dir);
		out = make_float2(p.x + static_cast<float>(v.x) * dom_cfg::WIDTH_F,
		                  p.y + static_cast<float>(v.y) * dom_cfg::HEIGHT_F);
		return true;
	}

	// The observer's walk of own site r's bond packs: visit(w) for every
	// in-range partner in stored order — the same order as walk_pairlist,
	// WITHOUT its one-ahead prefetch: the prefetched word had to live across
	// the (heavy) visit body and was spilled to local memory (SASS-confirmed
	// 2026-10-23). Two packs at most (BondPairList); an out-of-range index is
	// skipped silently (the owner of the list logs corruption, not observers).
	template<typename Visit>
	__device__ __forceinline__ void walk_bond_packs(const BlockCtx& c, const int r, const uint16_t own_win, Visit visit) {
		constexpr int PACKS = data_set::BondPairList::PARTNERS_STRUCT_LIMIT;
		constexpr int PACK_SIZE = data_set::PairListPartners6::MAX_PARTNERS;
		// Unsigned indexing: a signed index costs a sign-extension word for the
		// 64-bit address (ptxas kept it spilled across the body; SASS 2026-10-23).
		const uint32_t ur = static_cast<uint32_t>(r);
		for (int p = 0; p < PACKS; ++p) {
			const data_set::PairListPartners6 pack = c.bw->pairlist.partners[p][ur];
			const int size = static_cast<int>(pack.size());
			for (int s = 0; s < size; ++s) {
				const uint16_t w = static_cast<uint16_t>(own_win + pack.get(static_cast<uint32_t>(s)));
				if (w >= c.total_win_lj) continue;
				visit(w);
			}
			if (size < PACK_SIZE) break;
		}
	}

	// Walk the own site r's bond pack; call emit(k, ends) for every bond this
	// half EMITS (its key is the smaller one). Returns the emitted count.
	template<typename Emit>
	__device__ __forceinline__ int walk_site(const BlockCtx& c, const int r, Emit emit) {
		const uint32_t ur = static_cast<uint32_t>(r);   // unsigned: no sign-extension word (see walk_bond_packs)
		const uint16_t own_win = c.lj->dom_spatial.to_win_spatial[ur];
		const data_set::mol_scatter_ref own_ref = c.lj->dom_spatial.to_molecule[ur];
		const EndKey own_key = key_of(c, own_ref.get_mol_ref(), own_ref.get_lj_id());

		float2 own_end;
		if (c.molecules_mode) {
			if (!com_of(c, own_ref.get_mol_ref(), own_end)) return 0;
		} else {
			own_end = c.lj->win_spatial.position[own_win].to_float2();
		}

		int n = 0;
		walk_bond_packs(c, r, own_win, [&](const uint16_t w)
		{
			const data_set::mol_lj_ref p_ref = c.lj->win_spatial.molecule_ref[w];
			const EndKey p_key = key_of(c, p_ref.get_mol_ref(), p_ref.get_lj_id());
			if (!key_less(own_key, p_key)) return;   // the other half emits
			float2 p_end;
			if (c.molecules_mode) {
				if (!com_of(c, p_ref.get_mol_ref(), p_end)) return;
			} else {
				p_end = c.lj->win_spatial.position[w].to_float2();
			}
			emit(n, BondEnds{ own_win, w, own_ref, p_ref, own_end, p_end });
			++n;
		});
		return n;
	}

	// Shared per-block setup. Returns false (block-uniformly) when the block has
	// nothing to do: unmapped domain, outside the viewed rect, no bond aux, or
	// the producer flag says no packs this update.
	// `want_multi`: the EMIT split — +1 = serve only the slots COUNT voted,
	// −1 = only the unvoted, 0 = all (COUNT itself). Checked before any
	// pointer load so a routed-away block costs one int read.
	__device__ __forceinline__ bool setup_block(const BondGatherInput& in, const int domain_idx,
		int& slot, BlockCtx& c, int2* sh_grids, const data_set::Domain** sh_domains,
		const data_set::BondCatalog** sh_catalogs, const int want_multi = 0)
	{
		const igw::DomainOffsets* off = in.domain_offsets[domain_idx];
		if (off == nullptr) return false;
		const int lx = off->domain_offset.x - in.rect.x0;
		const int ly = off->domain_offset.y - in.rect.y0;
		if (lx < 0 || lx >= in.rect.w || ly < 0 || ly >= in.rect.h) return false;
		slot = ly * in.rect.w + lx;
		if (slot < 0 || slot >= in.slot_bound) return false;
		if (want_multi != 0 && (in.layer.multi[slot] != 0) != (want_multi > 0)) return false;

		const data_set::DomainWorkspace* ws = in.workspace.workspace(domain_idx);
		const data_set::BondWorkspace* bw = in.workspace.bond(domain_idx);
		if (ws == nullptr || bw == nullptr) return false;
		if (bw->has_packs == 0) return false;   // the producer flag: no packs this update

		if (threadIdx.x < igw::directions::COUNT) {
			const char2 v = igw::directions::vec_from_idx(static_cast<uint8_t>(threadIdx.x));
			sh_grids[threadIdx.x] = make_int2(off->domain_offset.x + v.x, off->domain_offset.y + v.y);
			const int n_idx = in.neighbors[domain_idx].neighbor_indices[threadIdx.x];
			const data_set::Domain* d = in.molecules_mode ? in.accessor.get_domain(n_idx) : nullptr;
			sh_domains[threadIdx.x] = d;
			sh_catalogs[threadIdx.x] = (d != nullptr) ? in.accessor.bond_catalog(n_idx) : nullptr;
		}
		__syncthreads();

		c.lj = &ws->lj_data;
		c.bw = bw;
		c.grids = sh_grids;
		c.domains = sh_domains;
		c.catalogs = sh_catalogs;
		c.total_win_lj = ws->lj_data.win_spatial.layout.total_elements;
		c.molecules_mode = in.molecules_mode;
		return true;
	}

	__device__ __forceinline__ int own_site_count(const BlockCtx& c) {
		const int n = c.lj->dom_spatial.layout.total_elements;
		constexpr int LIMIT = physics_engine::DomOps::Cfg::LJ_LIMIT;
		return (n > LIMIT) ? LIMIT : n;
	}

	// ---- packed: strain + multiplicity (snapshot.h bond_packing) ------------

	static constexpr int LJ_TYPES = data_set::TypePalette::LJ_SLOTS;

	// The per-block σ-half table (emit only): one shared copy of the window
	// palette's LJ σ/2 (the window's lj_type bytes are palette indices)
	// instead of a dependent global lookup per bond end.
	__device__ __forceinline__ void load_sigma_halves(const data_set::TypePalette* pal, float* sh_sigma_half) {
		const int n = pal->lj_count;
		for (int t = threadIdx.x; t < n; t += blockDim.x)
			sh_sigma_half[t] = pal->potential[t].get_sigma_half();
		__syncthreads();
	}

	// The bond's strain: the bonded SITES' window distance over σ_AB (the sum
	// of the two sites' σ halves) — the physical bond in either display mode.
	__device__ __forceinline__ uint32_t strain_of(const BlockCtx& c, const BondEnds& e,
		const float* sh_sigma_half)
	{
		const float2 pa = c.lj->win_spatial.position[e.own_win].to_float2();
		const float2 pb = c.lj->win_spatial.position[e.p_win].to_float2();
		const float dx = pb.x - pa.x;
		const float dy = pb.y - pa.y;
		const float sigma_ab = sh_sigma_half[c.lj->win_spatial.lj_type_lambda[e.own_win].lj_type]
		                     + sh_sigma_half[c.lj->win_spatial.lj_type_lambda[e.p_win].lj_type];
		return bond_packing::strain_bits(sqrtf(dx * dx + dy * dy) / sigma_ab);
	}

	// ---- multiplicity (Molecules mode) ---------------------------------------
	// (m, i) of a bond in its molecule pair: m = the number of bonds between
	// the two molecules; i = the geometric rank — the signed offset of each
	// sibling's site midpoint from the COM axis along the shader's normal
	// (−t.y, t.x), ties by (rank, ord). Every sibling's offset is evaluated by
	// the SAME expression, so all lines of a pair agree on the order.
	//
	// Two sources of the sibling set (docs/bond_multiplicity_perf_problem.md):
	//  - the WARM path: the emitting molecule A is LOCAL (home = this domain)
	//    and every one of its sites is an own site of this block. Then all
	//    of A's bonds live in the packs this block already walks, and the
	//    siblings of (A, B) are the pack partners of A's sites whose window
	//    `molecule_ref` is B. The missing "site -> the molecule's other sites"
	//    link is the per-block shared map `sh_site_of_row[home row] = r`,
	//    built once per block from the canonical row = mol_to_sites.start +
	//    rank (bond_catalog.h) — no atomics (a rank is unique in its
	//    molecule), so the map and everything derived from it is
	//    deterministic. m counts RESOLVED bonds (= the lines drawn); the
	//    partner comes from the window, so a tag collision cannot add a
	//    phantom sibling here.
	//  - the COLD fallback (a straddling A — sites owned by two domains — or
	//    a foreign A): A's catalog records pointing at B's tag. The split is
	//    per PAIR: A is either complete in its home block (all its bonds
	//    take the warm path there) or complete nowhere (all take the
	//    fallback), so the two never disagree inside one pair.
	//
	// BOTH molecule types ride the site refs the walk already holds
	// (`mol_scatter_ref` / the window's `molecule_ref` extra byte) and the
	// site counts sit in a shared table — a pair of single-site molecules
	// exits with ZERO extra global loads.
	//
	// Measured record (§10 of the brief): the warm path is PARITY with the
	// catalog on dimers; four further structures (a warp per molecule, the
	// catalog molecule-major with a resolve receipt, the same staged into
	// shared, a sibling table by segment index) all landed at 180–870 µs
	// against this version's 190 — the cost is the relational work per bond
	// itself, not the data source. Kept as the accepted form.
	static constexpr int ROW_SLOTS = data_set::BondCatalog::ROW_SLOTS;
	static constexpr int SITE_ROWS = data_set::BondCatalog::SITE_ROWS;
	static constexpr int MOL_TYPES = data_set::TypePalette::MOL_SLOTS;
	static constexpr uint16_t ROW_SITE_NONE = 0xFFFF;
	static_assert(core::config::lj::PER_DOMAIN_LIMIT < 0xFFFF, "ROW_SITE_NONE must stay outside the own-site range");

	__device__ __forceinline__ void load_site_counts(const data_set::TypePalette* pal, uint8_t* sh_site_count) {
		const int n = pal->mol_count;
		for (int t = threadIdx.x; t < n; t += blockDim.x)
			sh_site_count[t] = static_cast<uint8_t>(pal->site_count_of(t));
		// (the caller's next __syncthreads publishes it)
	}

	// The per-block home-row -> own-site map (warm path). Rows of LOCAL
	// molecules only; a row stays NONE when its site is owned by a neighbour
	// (the straddling case) or the molecule is foreign. Ends on a
	// __syncthreads (the map is published).
	__device__ __forceinline__ void build_site_of_row(const BlockCtx& c, uint16_t* sh_site_of_row) {
		for (int row = threadIdx.x; row < SITE_ROWS; row += blockDim.x)
			sh_site_of_row[row] = ROW_SITE_NONE;
		__syncthreads();
		const data_set::BondCatalog* cat = c.catalogs[igw::directions::SELF];
		if (cat != nullptr) {
			const int n = own_site_count(c);
			for (int r = threadIdx.x; r < n; r += blockDim.x) {
				const data_set::mol_scatter_ref ref = c.lj->dom_spatial.to_molecule[r];
				const data_set::mol_ref mr = ref.get_mol_ref();
				if (mr.get_domain_dir() != igw::directions::SELF) continue;
				const int row = cat->mol_to_sites[mr.get_mol_idx()].start + ref.get_lj_id();
				if (row >= 0 && row < SITE_ROWS) sh_site_of_row[row] = static_cast<uint16_t>(r);
			}
		}
		__syncthreads();
	}

	// The geometric side of a sibling (rank of A's site, ord of B's site):
	// dot(nrm, midpoint − a) with midpoint = ½(a + R_a·p_a + b + R_b·p_b);
	// the (b − a) term is ⟂ nrm and drops out.
	struct SideGeometry {
		const data_set::TypePalette* rel;   // the window palette (type_a/type_b are palette slots)
		int    type_a, type_b;
		float2 cs_a, cs_b, nrm;

		__device__ __forceinline__ float side(const int rank, const int ord) const {
			const float2 pa = rel->site_rel_pos[rel->site_row(type_a, rank)].to_float2();
			const float2 pb = rel->site_rel_pos[rel->site_row(type_b, ord)].to_float2();
			const float mx = (pa.x * cs_a.x - pa.y * cs_a.y) + (pb.x * cs_b.x - pb.y * cs_b.y);
			const float my = (pa.x * cs_a.y + pa.y * cs_a.x) + (pb.x * cs_b.y + pb.y * cs_b.x);
			return nrm.x * mx + nrm.y * my;
		}
	};

	__device__ __forceinline__ SideGeometry side_geometry(const BlockCtx& c, const BondEnds& e,
		const data_set::TypePalette* rel)
	{
		const data_set::mol_ref ra = e.own_ref.get_mol_ref();
		const data_set::mol_ref rb = e.p_ref.get_mol_ref();
		SideGeometry g;
		g.rel = rel;
		g.type_a = e.own_ref.get_additional_data();
		g.type_b = e.p_ref.get_additional_data();
		g.cs_a = c.domains[ra.get_domain_dir()]->molecules.orientation[ra.get_mol_idx()].cos_sin();
		g.cs_b = c.domains[rb.get_domain_dir()]->molecules.orientation[rb.get_mol_idx()].cos_sin();
		g.nrm = make_float2(-(e.b.y - e.a.y), e.b.x - e.a.x);
		return g;
	}

	// Does the sibling (rank, ord) precede self in the geometric order?
	__device__ __forceinline__ bool sibling_before(const float sd, const int rank, const int ord,
		const float self_side, const int self_rank, const int self_ord)
	{
		return sd < self_side ||
			(sd == self_side && (rank < self_rank || (rank == self_rank && ord < self_ord)));
	}

	// The COLD fallback: A's catalog records pointing at B's tag. A dictionary
	// tag collision can only add a phantom sibling (a gap in the row of
	// lines) — visual, birthday-rare.
	__device__ __forceinline__ uint32_t multiplicity_catalog(const BlockCtx& c, const BondEnds& e,
		const int n_b, const data_set::TypePalette* rel)
	{
		const data_set::mol_ref ra = e.own_ref.get_mol_ref();
		const data_set::mol_ref rb = e.p_ref.get_mol_ref();
		const data_set::BondCatalog* cat_a = c.catalogs[ra.get_domain_dir()];
		const data_set::BondCatalog* cat_b = c.catalogs[rb.get_domain_dir()];
		if (cat_a == nullptr || cat_b == nullptr) return 0u;
		const int mol_a = ra.get_mol_idx();
		const int mol_b = rb.get_mol_idx();
		const uint32_t tag_b = cat_b->bond_tag[mol_b];
		if (tag_b == 0) return 0u;
		const data_set::Chunk rows = cat_a->mol_to_sites[mol_a];

		// Pass 1 — m only (tag compares): a single bond never pays the geometry.
		int m = 0;
		for (int k = 0; k < rows.length; ++k) {
			const int row = rows.start + k;
			const int cnt = min(static_cast<int>(cat_a->partner_count[row]), ROW_SLOTS);
			for (int s = 0; s < cnt; ++s)
				m += (cat_a->partner_tag[row][s] == tag_b && cat_a->partner_ord[row][s] < n_b) ? 1 : 0;
		}
		if (m <= 1) return 0u;

		// Pass 2 — i: the geometric rank among the m siblings.
		const SideGeometry g = side_geometry(c, e, rel);
		const int self_rank = e.own_ref.get_lj_id();
		const int self_ord = e.p_ref.get_lj_id();
		const float self_side = g.side(self_rank, self_ord);
		int i = 0;
		for (int k = 0; k < rows.length; ++k) {
			const int row = rows.start + k;
			const int cnt = min(static_cast<int>(cat_a->partner_count[row]), ROW_SLOTS);
			for (int s = 0; s < cnt; ++s) {
				if (cat_a->partner_tag[row][s] != tag_b) continue;
				const int ord = cat_a->partner_ord[row][s];
				if (ord >= n_b) continue;   // a colliding tag of a smaller type: not this pair
				if (k == self_rank && ord == self_ord) continue;
				if (sibling_before(g.side(k, ord), k, ord, self_side, self_rank, self_ord)) ++i;
			}
		}
		return bond_packing::class_bits(m, i);
	}

	// Visit every pack partner of own site r' whose molecule is B: visit(ord).
	template<typename Visit>
	__device__ __forceinline__ void for_each_partner_in(const BlockCtx& c, const int r,
		const data_set::mol_ref rb, Visit visit)
	{
		const uint16_t own_win = c.lj->dom_spatial.to_win_spatial[static_cast<uint32_t>(r)];
		walk_bond_packs(c, r, own_win, [&](const uint16_t w)
		{
			const data_set::mol_lj_ref p = c.lj->win_spatial.molecule_ref[w];
			if (p.get_mol_ref() == rb) visit(static_cast<int>(p.get_lj_id()));
		});
	}

	// (m, i) of the bond: the warm pack path when A is local and complete in
	// this block, the catalog fallback otherwise.
	__device__ __forceinline__ uint32_t multiplicity_of(const BlockCtx& c, const BondEnds& e,
		const uint8_t* sh_site_count, const uint16_t* sh_site_of_row,
		const data_set::TypePalette* rel)
	{
		const int n_a = sh_site_count[e.own_ref.get_additional_data()];
		const int n_b = sh_site_count[e.p_ref.get_additional_data()];
		if (n_a == 1 && n_b == 1) return 0u;   // single-site pair: m = 1

		const data_set::mol_ref ra = e.own_ref.get_mol_ref();
		if (ra.get_domain_dir() != igw::directions::SELF) return multiplicity_catalog(c, e, n_b, rel);
		const data_set::BondCatalog* cat = c.catalogs[igw::directions::SELF];
		if (cat == nullptr) return 0u;
		const int start = cat->mol_to_sites[ra.get_mol_idx()].start;   // L1-hot since the map build
		bool complete = (start >= 0 && start + n_a <= SITE_ROWS);
		for (int k = 0; complete && k < n_a; ++k)
			complete = (sh_site_of_row[start + k] != ROW_SITE_NONE);
		if (!complete) return multiplicity_catalog(c, e, n_b, rel);

		const data_set::mol_ref rb = e.p_ref.get_mol_ref();
		// ONE pass over the packs: m = the resolved bonds of A's sites whose
		// partner is B, i = those before self in the geometric order. The
		// geometry is set up first (two orientation loads) so a single walk
		// serves both — the walk's dependent-load chain is the cost here, not
		// the geometry.
		const SideGeometry g = side_geometry(c, e, rel);
		const int self_rank = e.own_ref.get_lj_id();
		const int self_ord = e.p_ref.get_lj_id();
		const float self_side = g.side(self_rank, self_ord);
		int m = 0, i = 0;
		for (int k = 0; k < n_a; ++k) {
			for_each_partner_in(c, sh_site_of_row[start + k], rb, [&](const int ord) {
				++m;
				if (k == self_rank && ord == self_ord) return;
				if (sibling_before(g.side(k, ord), k, ord, self_side, self_rank, self_ord)) ++i;
			});
		}
		return bond_packing::class_bits(m, i);
	}

	// ---- COUNT: segments per viewed slot (count[] must be pre-zeroed) --------
	// In Molecules mode the block also VOTES the slot's multiplicity flag
	// (multi[] pre-zeroed): any emitted bond with a multi-site end. The flag
	// routes the slot to one of the two EMIT launches.
	__global__ void __launch_bounds__(BLOCK_SIZE) bond_count_kernel(BondGatherInput in)
	{
		const int domain_idx = blockIdx.y;
		if (domain_idx >= in.domains_count) return;
		__shared__ int2 sh_grids[igw::directions::COUNT];
		__shared__ const data_set::Domain* sh_domains[igw::directions::COUNT];
		__shared__ const data_set::BondCatalog* sh_catalogs[igw::directions::COUNT];
		__shared__ uint8_t sh_site_count[MOL_TYPES];
		int slot = -1;
		BlockCtx c{};
		if (!setup_block(in, domain_idx, slot, c, sh_grids, sh_domains, sh_catalogs)) return;
		if (c.molecules_mode) {
			load_site_counts(&c.lj->palette, sh_site_count);
			__syncthreads();
		}

		int multi = 0;
		core::common::kernel_prefabs::block_exclusive_prefix_scan<BLOCK_SIZE>(
			[&](const int r) {
				return walk_site(c, r, [&](int, const BondEnds& e) {
					if (c.molecules_mode)
						multi |= (sh_site_count[e.own_ref.get_additional_data()] > 1) |
						         (sh_site_count[e.p_ref.get_additional_data()] > 1);
				});
			},
			[](const int, const int, const int) {},
			[&](const int total) { in.layer.count[slot] = total; },
			own_site_count(c));
		if (c.molecules_mode) {
			const int any = __syncthreads_or(multi);
			if (threadIdx.x == 0) in.layer.multi[slot] = any;
		}
	}

	// ---- EMIT: the same walk, writes at prefix[slot] + block-scan rank -------
	// Two instantiations, one launch each; a slot is served by exactly one:
	//   FULL = false — the LIGHT kernel: strain only (the small register
	//     footprint); skips the slots COUNT voted (Molecules mode);
	//   FULL = true  — the FULL kernel: strain + multiplicity (the shared
	//     row map, the warm pack siblings, the catalog fallback); runs ONLY
	//     on the voted slots (launched in Molecules mode only).
	template<bool FULL>
	__global__ void __launch_bounds__(BLOCK_SIZE) bond_emit_kernel(BondGatherInput in)
	{
		const int domain_idx = blockIdx.y;
		if (domain_idx >= in.domains_count) return;
		__shared__ int2 sh_grids[igw::directions::COUNT];
		__shared__ const data_set::Domain* sh_domains[igw::directions::COUNT];
		__shared__ const data_set::BondCatalog* sh_catalogs[igw::directions::COUNT];
		int slot = -1;
		BlockCtx c{};
		// The route: FULL serves the voted slots only; LIGHT the unvoted
		// (every slot in Atoms mode — nothing votes there). Block-uniform.
		const int want_multi = FULL ? +1 : (in.molecules_mode ? -1 : 0);
		if (!setup_block(in, domain_idx, slot, c, sh_grids, sh_domains, sh_catalogs, want_multi)) return;
		const int base = in.layer.prefix[slot];
		__shared__ float sh_sigma_half[LJ_TYPES];
		load_sigma_halves(&c.lj->palette, sh_sigma_half);   // its __syncthreads publishes the table

		if constexpr (!FULL) {
			core::common::kernel_prefabs::block_exclusive_prefix_scan<BLOCK_SIZE>(
				[&](const int r) { return walk_site(c, r, [](int, const BondEnds&) {}); },
				[&](const int r, const int value, const int exclusive) {
					if (value <= 0) return;
					walk_site(c, r, [&](const int k, const BondEnds& e) {
						const int idx = base + exclusive + k;
						if (idx < 0 || idx >= in.capacity) return;   // over capacity: dropped
						BondVisualSegment s;
						s.a = vis_pos_t(e.a);
						s.d = __floats2half2_rn(e.b.x - e.a.x, e.b.y - e.a.y);
						s.packed = strain_of(c, e, sh_sigma_half);
						in.layer.segments[idx] = s;
					});
				},
				[](const int) {},
				own_site_count(c));
		} else {
			__shared__ uint8_t  sh_site_count[MOL_TYPES];
			__shared__ uint16_t sh_site_of_row[SITE_ROWS];
			load_site_counts(&c.lj->palette, sh_site_count);
			build_site_of_row(c, sh_site_of_row);   // its __syncthreads publish both
			const data_set::TypePalette* rel = &c.lj->palette;

			core::common::kernel_prefabs::block_exclusive_prefix_scan<BLOCK_SIZE>(
				[&](const int r) { return walk_site(c, r, [](int, const BondEnds&) {}); },
				[&](const int r, const int value, const int exclusive) {
					if (value <= 0) return;
					walk_site(c, r, [&](const int k, const BondEnds& e) {
						const int idx = base + exclusive + k;
						if (idx < 0 || idx >= in.capacity) return;   // over capacity: dropped
						BondVisualSegment s;
						s.a = vis_pos_t(e.a);
						s.d = __floats2half2_rn(e.b.x - e.a.x, e.b.y - e.a.y);
						s.packed = strain_of(c, e, sh_sigma_half)
							| multiplicity_of(c, e, sh_site_count, sh_site_of_row, rel);
						in.layer.segments[idx] = s;
					});
				},
				[](const int) {},
				own_site_count(c));
		}
	}
}
