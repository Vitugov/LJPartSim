#pragma once

#include <cstdint>
#include "core/configs/lj_config.h"
#include "core/configs/molecules_config.h"
#include "core/configs/bond_wca_config.h"
#include "data_set/primitives/chunk.h"
#include "data_set/structures/bond_record.h"

// Bond links: the Domain-side PERSISTENT section (docs/bond_links_design.md §2).
// Lives in the igw CONTENT block right after Domain ([Domain | BondCatalog?],
// content_layout.h) — paged, saved and transferred with the domain by the same
// machinery, zero extra bookkeeping. Allocated ONLY when bonds are enabled at
// init (BondSettings.enabled) — a bond-free world pays nothing; cross-mode
// loads are rejected by the existing PageIO domain_block_size guard.
// INVARIANT: all-zero bytes MUST always read as "no bonds" — new domains are
// stamped from a zeroed template and the bond section is not stamped by the
// worldgen providers (zero partner_count + zero rows = empty everywhere).
//
// LAYOUT (owner 2026-07-16): STATIC per-SITE rows — the capacity contract is
// per site, so the row is where the layout is static. Row index = the domain's
// canonical LJ-site enumeration (molecule-major × site ordinal; the
// molecule -> first-row mapping is a prefix over lj_counts[type] in canonical
// molecule order — a pure function of the sorted content, rebuilt into the
// workspace when needed, never persisted; single-site worlds degenerate to
// row = molecule index). Consequences: a molecule's records = its consecutive
// rows (migration package = sites(type) x LIMIT slots, size fixed by TYPE);
// the rescatter moves rows by the SAME permutation as the molecules; row
// edits are strictly local (insert into the canonical prefix / shift the
// <= LIMIT-1 tail). The materialized {start,length} link array of the first
// edition is GONE — superseded by this scheme.
namespace particle_craft::data_set
{
	struct BondCatalog {
		static constexpr int SITE_ROWS = core::config::lj::PER_DOMAIN_LIMIT;
		static constexpr int ROW_SLOTS = core::config::bondwca::BOND_PER_SITE_LIMIT;

		// ---- Addressing (ROOT data, owner 2026-07-16) ----
		// The molecule <-> site-row mappings live HERE, not in the workspace:
		// a paged-out domain must keep its bonds addressable (Domain = the
		// persistent store, DomainWorkspace = RAM rebuilt per update) — without
		// these two arrays the record planes below are unreadable garbage.
		// Both are maintained by the SAME passes that reorder/edit the content:
		// the prep rescatter rebuilds them wholesale (they are a pure function
		// of the sorted molecule order x types), spawn appends, worldgen static
		// bonds stamp them together with the records.

		// The D2 identity: u32 birth-hash tag per molecule (write-once; 0 =
		// "no tag" — the generator remaps a zero hash). Lives HERE, not in
		// Molecules: the molecule machinery never reads it — the bond phase
		// moves it (scatter permutes by old_to_new, transfer packages carry it).
		uint32_t bond_tag[core::config::molecules::PER_DOMAIN_LIMIT];

		// The PERSISTENT per-molecule LIQ COORDINATE (schema Б′; the owner's
		// constitutional line 2026-07-22: whatever survives the update
		// boundary lives ONLY in persistent domain sections). RAW value
		// 0..LIQ_FULL — position inside the melt window, saturating at both
		// ends; the force WEIGHT is derived from it at use, never stored
		// (base_types §liq_t; under BAND = 0 coordinate and weight coincide —
		// the runway band (Ф5) splits them, and the GATES keep reading the
		// coordinate). The stored value is the latch's BOOKING ANCHOR and is
		// kept consistent with e_int on the integer grid by the integer-first
		// bake (liq := f(e_after_payment)); the one sanctioned inconsistency
		// is a STALLED debtor (deferred step, e at the 1-quantum floor).
		// Birth init is the LAZY rule in the front mark: e_int == 0 ⇔ the
		// birth ledger → liq := f(0) WITHOUT a booking (a birth is not a
		// transition; the stall floor keeps live molecules at e ≥ 1, so a
		// drained debtor can never masquerade as a newborn — В2; the full
		// birth-rule rework is a recorded deferred task). The all-zero
		// template invariant holds: 0 = f(0) for every bondable-below-window
		// type; the first bake lifts bondable:false types to their saturating
		// LIQ_FULL. Transport: the row scatter permutes it with bond_tag, the
		// transfer package carries it (2 B/molecule), save/load rides the
		// content block (the size change IS the bond-section version bump).
		liq_t liq[core::config::molecules::PER_DOMAIN_LIMIT];

		// mol -> {start = first site row, length = site count of the type}.
		Chunk mol_to_sites[core::config::molecules::PER_DOMAIN_LIMIT];

		// row -> {start = molecule index, length = site rank inside it}
		// (the Chunk fields reused as a generic u16|u16 pair — one 4 B read).
		Chunk site_to_mol[core::config::lj::PER_DOMAIN_LIMIT];

		// ---- Records ----
		// Live records per site row (authoritative delimiter: live = prefix
		// [0, count), tail zero-filled — the bond_record.h row discipline).
		// Also the formation capacity gate (count == ROW_SLOTS -> reject) and
		// the source of the published per-molecule bond-count byte (§4b).
		uint8_t partner_count[SITE_ROWS];

		// SoA planes of {partner_tag, partner_ord} (bond_record.h): 5 B/record;
		// own_ord is the row's site ordinal by construction.
		uint32_t partner_tag[SITE_ROWS][ROW_SLOTS];
		uint8_t  partner_ord[SITE_ROWS][ROW_SLOTS];
	};
}
