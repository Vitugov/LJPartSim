#pragma once

#include "data_set/structures/physics_constants_lookup.h"
#include "core/substances/substances_data.h"
#include "gcore/log_macro.h"

namespace particle_craft::lookup {

	struct PhysicsConstantsBuilder {
		using ValueType = data_set::PhysicsConstantsLookup;
		using ArgType = substances::SubstancesData;

		static data_set::PhysicsConstantsLookup build(const ArgType& data) {
			const float2 gravity = make_float2(data.gravity_x, data.gravity_y);

			data_set::PhysicsConstantsLookup result(gravity);

			LOG_DEBUG("PhysicsConstantsBuilder: gravity=({}, {})", gravity.x, gravity.y);

			return result;
		}
	};
}
