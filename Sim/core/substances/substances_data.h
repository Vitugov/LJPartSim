#pragma once

#include "core/substances/substance_shared_types.h"

namespace particle_craft::substances {

struct SubstancesData {
	float gravity_x;
	float gravity_y;
	int lj_types_count;
	const LJType* lj_types;
	int molecule_types_count;
	const MoleculeType* molecule_types;
};

}
