#pragma once

#include "core/uni_pos.h"
#include "core/uni_pos_std_hash.h"
#include "domains_update_calculator.h"
#include <unordered_set>
#include <vector>
#include <cuda_runtime.h>


namespace igw::active
{
	/**
	 * Registry of permanently active domains.
	 * Holds a set of positions (UniPos) that are marked as "always active".
	 * Independent of ActiveDomainsIndex — works only with positions.
	 * An empty registry acts as a no-op: filter returns all positions as-is.
	 */
	class ConstantActiveDomainsRegistry {
	private:
		std::unordered_set<UniPos, UniPosHash, UniPosEqual> constant_positions;

		// Filter out positions, removing the permanently active ones
		std::vector<int2> filter_non_constant_active(const std::vector<int2>& positions, int world_index) const {
			if (constant_positions.empty()) return positions;
			std::vector<int2> result;
			result.reserve(positions.size());
			for (const auto& pos : positions) {
				if (constant_positions.count(UniPos(world_index, pos)) == 0) {
					result.push_back(pos);
				}
			}
			return result;
		}

	public:
		ConstantActiveDomainsRegistry() = default;

		// Set/clear permanent activity for a set of positions
		void set_constant_active(const int2* positions, int count, int world_index, bool is_active) {
			for (int i = 0; i < count; i++) {
				UniPos upos(world_index, positions[i]);
				if (is_active) {
					constant_positions.insert(upos);
				}
				else {
					constant_positions.erase(upos);
				}
			}
		}

		// Check whether a position is permanently active
		bool is_constant_active(const UniPos& pos) const {
			return constant_positions.count(pos) > 0;
		}

		// All marked positions of one world (for clear-all)
		std::vector<int2> get_positions(int world_index) const {
			std::vector<int2> result;
			result.reserve(constant_positions.size());
			for (const auto& upos : constant_positions) {
				if (upos.world_id == world_index) {
					result.push_back(upos.position);
				}
			}
			return result;
		}

		// Filter the deltas — remove permanently active ones from both lists
		// Uses world_index from the deltas themselves (filled in by the calculator)
		void filter_deltas(DomainsUpdateSet& deltas) const {
			if (constant_positions.empty()) return;
			deltas.domains_to_add = filter_non_constant_active(deltas.domains_to_add, deltas.add_world_index);
			deltas.domains_to_remove = filter_non_constant_active(deltas.domains_to_remove, deltas.remove_world_index);
		}

		int get_constant_active_count() const { return static_cast<int>(constant_positions.size()); }
	};
}
