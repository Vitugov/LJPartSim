#pragma once

#include <stdexcept>
#include <string>
#include "core/configs/lj_config.h"


namespace particle_craft::lookup {

	// Shared limit checks for the lookup builders; `builder` names the caller
	// in the exception text (these used to hardcode one builder's name).

	inline void check_molecule_lj_limit_exceeded(const char* builder, const int mol_type, const int lj_cnt)
	{
		if (lj_cnt > core::config::lj::PER_MOLECULE_LIMIT) {
			throw std::runtime_error(
				std::string(builder) + ": molecule type LJ count exceeds limit "
				"(type=" + std::to_string(mol_type) +
				", count=" + std::to_string(lj_cnt) +
				", limit=" + std::to_string(core::config::lj::PER_MOLECULE_LIMIT) + ")"
			);
		}
	}
}
