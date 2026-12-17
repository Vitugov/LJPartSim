#pragma once

#include <cstdint>

// Bond record element types (docs/bond_links_design.md §2, per-SITE rows —
// owner 2026-07-16). Storage in BondCatalog is SoA planes over static
// [site][BOND_PER_SITE_LIMIT] rows: partner_tag u32 + partner_ord u8 = the
// honest 5 B/record. own_ord is NOT stored — it is the row's site ordinal by
// construction. BondRecord is the VALUE type for helpers that read/write a
// record as a whole; it is never stored as an array.
//
// Row discipline: live records form the row PREFIX (canonical order, length =
// BondCatalog::partner_count[site]); the tail is ZERO-filled — freed slots are
// zeroed so the section bytes stay canonical (bit-exact dumps) and the
// all-zero-bytes = "no bonds" invariant stays literal. partner_count is the
// authoritative delimiter; keeping birth-hash tags != 0 is a cheap insurance
// for eyeball debugging, not a load-bearing rule.
namespace particle_craft::data_set
{
	// Whole-record value type (storage stays SoA in BondCatalog).
	struct BondRecord {
		uint32_t partner_tag;
		uint8_t  partner_ord;
	};
}
