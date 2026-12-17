#pragma once

#include <cstdint>
#include "core/configs/molecules_config.h"
#include "core/configs/bond_wca_config.h"
#include "data_set/primitives/chunk.h"
#include "data_set/structures/data_set_aliases.h"
#include "data_set/structures/basic_pairlist.h"

// Bond links: the per-slot TRANSIENT workspace (docs/bond_links_design.md §3,
// docs/bond_storage_plan.md), a slot-neighbour of CoulombWorkspace in the igw
// AUX block ([DomainWorkspace | Gravity? | Coulomb? | Bond?],
// workspace_layout.h). Allocated ONLY when bonds are enabled at init
// (BondSettings.enabled); never paged, never saved — rebuilt every update.
namespace particle_craft::data_set
{
	// The bond transfer OUT-buffer (sender side). Indexed by the MOLECULAR
	// transfer-buffer position (buffer_pos artifact), so the receiver's linear
	// arrival correspondence (arrival_start[d] + i <-> leave_start[opp] + i)
	// addresses bond packages with zero extra bookkeeping. Row storage is the
	// BondCatalog shape (count + tag/ord planes); rows_span points into it
	// (start row, sites) — a prefix over sites in buffer-position order,
	// computed at export (deterministic: position-ordered, not arrival-ordered).
	// Overflow of BOND_TRANSFER_ROWS_LIMIT drops the molecule's bond data
	// LOUDLY (CAP_OVERFLOW_BOND_TRANSFER) — the molecule itself transfers fine.
	struct BondTransfer {
		static constexpr int MOLS = core::config::molecules::PER_DOMAIN_TRANSFER_LIMIT;
		static constexpr int ROWS = core::config::bondwca::BOND_TRANSFER_ROWS_LIMIT;
		static constexpr int ROW_SLOTS = core::config::bondwca::BOND_PER_SITE_LIMIT;

		uint32_t tag      [MOLS];    // the molecule's bond_tag rides the package
		liq_t    liq      [MOLS];    // the persistent liq coordinate rides it (Д5)
		Chunk    rows_span[MOLS];    // {start row in the planes below, sites}

		uint8_t  partner_count[ROWS];
		uint32_t partner_tag  [ROWS][ROW_SLOTS];
		uint8_t  partner_ord  [ROWS][ROW_SLOTS];
	};

	// The per-window tag dictionary (bond resolve, bond_preparation_plan §3):
	// a batch GPU hashmap over the H2 molecule window — CSR bucket layout
	// (bucket = tag & (BUCKETS - 1)), entries CANONICALLY ordered within a
	// bucket by (tag, h2 index) — D1-clean bytes. Payload = the H2 window
	// molecule index. Molecules with tag 0 ("no bonds") are NOT entered —
	// they can be nobody's partner; lookup = a short bucket segment scan.
	// Rebuilt every update by the resolve phase; consumed within the Stage.
	struct BondDictionary {
		static constexpr int BUCKETS  = core::config::bondwca::BOND_DICT_BUCKETS;
		static constexpr int CAPACITY = WinH2::MOLECULES_LIMIT;
		static_assert(CAPACITY <= 0xFFFF, "dictionary entry indices are u16");

		uint16_t bucket_start[BUCKETS + 1];   // CSR starts; [BUCKETS] = total entries
		uint32_t entry_tag[CAPACITY];         // bucket-segmented tags
		uint16_t entry_mol[CAPACITY];         // payload: H2 window molecule index
	};

	// The bond instance of the packed partner-list family (bond resolve,
	// bond_preparation_plan §4) — the FOURTH client (BasePairList /
	// SystemsPairList notes / ChargePairList precedents): owners = OWN dom
	// sites (the family convention), partners = 10-bit win_spatial deltas,
	// 2 packs per site. 10-bit reach is VALID by the 2.0σ-cut argument (bond
	// reach ~9 Å < the LJ reach 12.5 Å that already lives with these deltas).
	// A partner that cannot be resolved or encoded is a silent MISS ("абонент
	// недоступен — перезвоните позднее"); once rupture makes long bonds
	// impossible, the delta miss becomes a LOUD marker (BOND_DELTA_OVERFLOW,
	// recorded requirement).
	using BondPairList = BasicPairList<core::config::bondwca::BOND_PER_SITE_LIMIT,
	                                   lj_config::PER_DOMAIN_LIMIT>;

	// The Wall/WCA instances of the pairlist family (bond dynamics plan
	// §A4/§A6) — the 5th/6th clients: owners = OWN dom sites, partners =
	// 10-bit win_spatial deltas, 3 packs per site (WALL_PARTNERS_LIMIT = 18).
	// WallList: every base-pairlist partner with r < WALL_COVERAGE_RADIUS
	// (σ_AB) — bonds INCLUDED, liq-blind; SORTED ascending by construction
	// (inherits the Verlet build traversal order — the named invariant).
	// WCAList = WallList − bonded pairs − liq_pair=1 pairs (the two-cursor
	// merge filter). Both DORMANT for forces until the forces package;
	// WCAList ⊆ WallList needs no own limit.
	using WallPairList = BasicPairList<core::config::bondwca::WALL_PARTNERS_LIMIT,
	                                   lj_config::PER_DOMAIN_LIMIT>;

	// The per-window-site liq plane (bond dynamics plan §A3; PLACEMENT =
	// owner decision 2026-07-17, the A1 ncu gate): liq lives HERE, not in a
	// widened LjTypeLambda — the widening cost a measured +4.3% on
	// LJInteraction (staging traffic) in EVERY world for a byte only bond
	// worlds consume. Indexed by the H1 win_spatial site index; REBAKED
	// whole every update by the liq bake (the §4 snapshot point — born
	// after X1/X2, frozen to end of update). 0 = fully solid, 255 = fully
	// liquid. Consumers today: WCA filter, formation notes (1x/update);
	// the narrow-loop force kernels join with the FORCES package as
	// bond-gated variants (staging 2+1 B/site — cheaper than the widened
	// struct's 4). Phantom window slots are baked to 0 (deterministic
	// bytes; their value is never consumed).
	// Formation note (dynamics plan §C2/§C3; encoding = execution Q&A В3):
	// {partner home active-slot u16 | partner row u16} — honest halves, NO
	// bit packing (survives active-set growth without silent wrap); active
	// slot indices are stable within one update. Sentinel 0xFFFFFFFF is
	// unambiguous (row 0xFFFF is impossible: SITE_ROWS < 65535). The plane
	// is indexed by the row's HOME catalog row and lives in the HOME
	// domain's workspace; the WRITER is the row's site AREA OWNER (possibly
	// cross-domain — the LJI precedent, unique writer per row), the READER
	// is the same area owner's fused kernel plus the PARTNER's confirm
	// (peer read via the note's own {slot, row}). Sentinel-initialized by a
	// rider on the dictionary launch (kills the PREVIOUS round's notes —
	// skin rows included; the dictionary->notes launch boundary is the
	// barrier).
	static constexpr uint32_t BOND_NOTE_NONE = 0xFFFFFFFFu;

	__host__ __device__ __forceinline__
	constexpr uint32_t bond_note_encode(uint16_t home_slot, uint16_t row) {
		return (static_cast<uint32_t>(home_slot) << 16) | row;
	}

	// (The thermal-rupture notes plane and its BOND_THERMAL_NOTE_NONE sentinel
	// died with the channel — schema B-prime, plan section 5.)

	// Latch-booking scratch (schema Б′ §2.6): the price sums S_i = ∂U/∂liq_i
	// are accumulated per HOME molecule by the area-owner site pass (int64
	// fixed-point atomicAdd — associative, the D2 rule; quanta = the meter
	// grid 2⁻²⁴), gated by the per-molecule FRONT flag the front mark set
	// (only deadband-crossing molecules pay the walk). Both planes are
	// per-update scratch of the liq-bake phase.
	static constexpr float BOND_S_QUANTUM     = 1.0f / 16777216.0f;
	static constexpr float BOND_S_INV_QUANTUM = 16777216.0f;

	struct BondWorkspace {
		BondTransfer transfer;
		BondDictionary dict;
		BondPairList pairlist;
		WallPairList wall_list;
		WallPairList wca_list;
		// The WINDOW plane of the liq coordinate: the distributor's peer-read
		// copy of the persistent value, filled ONCE per update AFTER the bake
		// (order (б)) — always the APPLIED weight of this update. Pre-bake
		// consumers (formation gates, birth δ) peer-read the home catalogs
		// directly; post-bake consumers (WCA filter, forces, meter) read this.
		liq_t liq[WinH1::LJ_LIMIT];
		uint32_t notes[lj_config::PER_DOMAIN_LIMIT];
		// The mutuality-prune verdict mask (Ф5): bit s = drop slot s of the
		// row. Written by the MARK launch (which only READS catalog rows),
		// consumed by the APPLY launch (the only row writer of the pass) —
		// the two-launch split is what makes the peer-row scans race-free
		// and the outcome deterministic (D1: a torn read of a row mid-
		// compaction could manufacture a one-sided drop).
		uint16_t prune_mask[lj_config::PER_DOMAIN_LIMIT];
		// (thermal_notes died with the thermal-rupture channel — schema Б′.)
		// Latch booking: front flags + S_i accumulators (per HOME molecule).
		uint8_t   front[core::config::molecules::PER_DOMAIN_LIMIT];
		long long s_q[core::config::molecules::PER_DOMAIN_LIMIT];
		// The OBITUARY channel (bond_obituary.cuh; вариант 1, owner
		// 2026-07-28): the DEAD molecules' OWN tags, published by the death
		// points, consumed AND cleared by the BondDeathDropPhase right after
		// each ring consolidation — STRICTLY INTRA-UPDATE, like every other
		// workspace field (nothing here survives an update boundary; the
		// former cross-boundary prune window is retired). Zero-initialized
		// with the aux block.
		// The per-domain producer flag of the bond render gather
		// (docs/bond_render_plan.md §2): 1 iff the fused resolve emitted at
		// least one pack delta for this domain THIS update. Written once per
		// domain per update by the fused resolve (block vote) — live update
		// and the pause's StageView alike; read by the render gather (early
		// exit). Intra-update like every field here.
		int      has_packs;
		int      obituary_count;
		int      obituary_overflow;   // 1 => the list is ignored this update
		uint32_t obituary[core::config::bondwca::BOND_OBITUARY_CAPACITY];
	};

	static_assert(lj_config::PER_DOMAIN_LIMIT < 0xFFFF,
		"the note row half must keep 0xFFFF outside the valid range "
		"(BOND_NOTE_NONE unambiguity)");
}
